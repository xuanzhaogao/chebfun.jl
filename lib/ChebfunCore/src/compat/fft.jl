# MATLAB-semantics FFTs on FFTW.jl. Use mfft/mifft (or the column
# primitives below) in numerical code to preserve MATLAB's real transforms
# and inverse normalization.
#
# For bitwise parity with single-threaded MATLAB R2025a, select an FFTW 3.3.8
# SSE2/AVX build using FFTW_jll's libfftw3_path preference before starting
# Julia. FFTW.jl needs the FFTW thread symbols even with one Julia thread.

# Single-threaded MATLAB uses one batched plan over the first 4*floor(k/4)
# columns and one plan per remaining column. Keep per-column transforms with
# Julia's bundled FFTW, where different SIMD kernels affect rounding.
_fft_matlab_batching() = FFTW.fftw_provider == "fftw" && FFTW.version == v"3.3.8"
_fft_nbatch(k::Integer) = _fft_matlab_batching() ? 4 * (k ÷ 4) : 0

const _FFT_THREAD_THRESHOLD = 1 << 17
const _FFT_UNSPECIFIED_THREADS = typemin(Int)

function _fft_thread_query_available(library, symbol)
    # Inspect the actual library for each precision. FFTW.version describes
    # only libfftw3, and preferences can select libfftw3f independently.
    handle = Libdl.dlopen(library)
    try
        return Libdl.dlsym_e(handle, symbol) != C_NULL
    finally
        Libdl.dlclose(handle)
    end
end

function _fft_detect_thread_queries()
    FFTW.fftw_provider == "fftw" || return (true, true)
    return (_fft_thread_query_available(FFTW.libfftw3_no_init, :fftw_planner_nthreads),
            _fft_thread_query_available(FFTW.libfftw3f_no_init, :fftwf_planner_nthreads))
end

@static if VERSION >= v"1.12"
    const _fft_thread_queries = Base.OncePerProcess{NTuple{2,Bool}}(_fft_detect_thread_queries)
else
    _fft_thread_queries() = _fft_detect_thread_queries()
end

_fft_has_thread_query(R=Float64) = _fft_thread_queries()[R === Float32 ? 2 : 1]

@inline function _fft_planner_threads(R)
    # MKL uses FFTW.jl's shared count. FFTW itself has a planner per precision.
    if R === Float32 && FFTW.fftw_provider == "fftw"
        return Int(ccall((:fftwf_planner_nthreads, FFTW.libfftw3f), Cint, ()))
    end
    return Int(FFTW.get_num_threads())
end

_fft_set_planner_threads(::Type{Float32}, count) =
    ccall((:fftwf_plan_with_nthreads, FFTW.libfftw3f), Cvoid, (Cint,), count)
_fft_set_planner_threads(::Type{Float64}, count) =
    ccall((:fftw_plan_with_nthreads, FFTW.libfftw3), Cvoid, (Cint,), count)

# The caller holds fftwlock and has checked that it can restore this count.
# Only change the precision being planned, even with mixed FFTW libraries.
function _fft_with_planner_threads(f::F, R, current, selected) where {F}
    selected == current && return f()
    FFTW.fftw_provider == "fftw" || return FFTW.set_num_threads(f, selected)
    _fft_set_planner_threads(R, selected)
    try
        return f()
    finally
        _fft_set_planner_threads(R, current)
    end
end

# With fftwlock held, preserve the single-precision count across calls to
# external code that may change it.
function _fft_preserve_single_threads(f)
    @nospecialize f
    FFTW.fftw_provider == "fftw" && _fft_has_thread_query(Float32) || return f()
    saved = _fft_planner_threads(Float32)
    try
        return f()
    finally
        if _fft_planner_threads(Float32) != saved
            _fft_set_planner_threads(Float32, saved)
        end
    end
end

# Idle workspaces belong to the process. The cache lock protects only
# ownership transfers. A leased workspace can run alongside other plans.
struct _FFTWorkspace{P,A,B}
    plan::P
    input::A
    output::B
end

mutable struct _FFTWorkspaceCache{K,W}
    lock::ReentrantLock
    idle::Dict{K,W}
    last_used::Dict{K,Tuple{UInt,Int}}  # timestamp and buffer bytes
    timestamp::UInt
    bytes::Int
end
function _FFTWorkspaceCache{K,W}() where {K,W}
    return _FFTWorkspaceCache(ReentrantLock(), Dict{K,W}(), Dict{K,Tuple{UInt,Int}}(), UInt(0), 0)
end
_fft_workspace_bytes(work) = sizeof(work.input) + sizeof(work.output)

@static if VERSION >= v"1.12"
    const _fft_workspace_cache = Base.OncePerProcess(_FFTWorkspaceCache{Tuple{DataType,Symbol,Int,Int},_FFTWorkspace})
else
    _fft_workspace_cache() = nothing
end

function _fft_take(cache, key)
    cache === nothing && return nothing
    return lock(cache.lock) do
        work = pop!(cache.idle, key, nothing)
        if work !== nothing
            _, bytes = pop!(cache.last_used, key)
            cache.bytes -= bytes
        end
        work
    end
end

function _fft_return(cache, key, work; limit=32 << 20, entries=128)
    cache === nothing && return
    bytes = _fft_workspace_bytes(work)
    bytes > limit && return
    lock(cache.lock) do
        haskey(cache.idle, key) && return
        while length(cache.idle) >= entries || cache.bytes + bytes > limit
            evict = first(argmin(entry -> first(last(entry)), cache.last_used))
            _, evicted_bytes = pop!(cache.last_used, evict)
            delete!(cache.idle, evict)
            cache.bytes -= evicted_bytes
        end
        cache.idle[key] = work
        cache.timestamp += 1
        cache.last_used[key] = (cache.timestamp, bytes)
        cache.bytes += bytes
    end
    return
end

# The key includes the input type and the planner count. The workspace
# cache lock is released before waiting for the planner. Recheck both the
# planner count and the cache after acquiring FFTW's lock.
function _fft_lease(makeplan::F, cache, prefix::Tuple, points::Int;
                    parity::Bool=false) where {F}
    return _fft_lease(makeplan, cache, prefix, points, Any, real(first(prefix)); parity)
end

function _fft_lease(makeplan::F, cache, prefix::Tuple, points::Int, ::Type{W},
                    ::Type{R}; parity::Bool=false) where {F,W,R}
    can_scope = !parity && _fft_has_thread_query(R)
    inherit_threads = can_scope && points >= _FFT_THREAD_THRESHOLD
    threads = !can_scope ? _FFT_UNSPECIFIED_THREADS : inherit_threads ? _fft_planner_threads(R) : 1
    key = (prefix..., threads)
    cached = _fft_take(cache, key)
    cached === nothing || return cached::W, key

    return lock(FFTW.fftwlock) do
        current = can_scope ? _fft_planner_threads(R) : _FFT_UNSPECIFIED_THREADS
        selected = inherit_threads ? current : threads
        plan_key = (prefix..., selected)
        work = _fft_take(cache, plan_key)
        if work === nothing
            work = _fft_with_planner_threads(makeplan, R, current, selected)
        end
        return work::W, plan_key
    end
end

# The public plan_brfft API sets PRESERVE_INPUT for one transformed dimension.
# Without that flag FFTW 3.3.8 can use the same kernels as MATLAB. For a batch,
# the half spectrum is a view of a full-size work matrix, preserving MATLAB's
# column stride on the complex side of the transform.
function _fft_destructive_c2r_plan(input::StridedArray{ComplexF64,N},
                                   output::StridedArray{Float64,N}) where {N}
    return FFTW.rFFTWPlan{ComplexF64,FFTW.BACKWARD,false,N}(
        input, output, (1,), FFTW.ESTIMATE, FFTW.NO_TIMELIMIT)
end

_fft_plan_buffers(kind::Symbol, n, Tin, Tout) = _fft_plan_buffers(Val(kind), n, Tin, Tout)

function _fft_plan_buffers(::Val{Kind}, n, ::Type{Tin}, ::Type{Tout}) where {Kind,Tin,Tout}
    h = n ÷ 2 + 1
    input = Vector{Tin}(undef, Kind === :c2r ? h : n)
    output = Vector{Tout}(undef, Kind === :r2c ? h : n)
    plan = if Kind === :fwd
        FFTW.plan_fft(input)
    elseif Kind === :bwd
        FFTW.plan_bfft(input)
    elseif Kind === :r2c
        FFTW.plan_rfft(input)
    elseif Tin === ComplexF64 && _fft_matlab_batching()
        _fft_destructive_c2r_plan(input, output)
    else
        FFTW.plan_brfft(input, n, (1,))
    end
    return _FFTWorkspace(plan, input, output)
end

function _fft_apply!(work::_FFTWorkspace, x)
    copyto!(work.input, x)
    mul!(work.output, work.plan, work.input)
    return copy(work.output)
end

# All four vector planners use the same one-dimension region representation.
# The cache key selects the plan type along with the buffer precision.
_fft_worktype(::Val{:fwd}, ::Type{T}, ::Type{T}) where {T} =
    _FFTWorkspace{FFTW.cFFTWPlan{T,FFTW.FORWARD,false,1,Tuple{Int}},Vector{T},Vector{T}}
_fft_worktype(::Val{:bwd}, ::Type{T}, ::Type{T}) where {T} =
    _FFTWorkspace{FFTW.cFFTWPlan{T,FFTW.BACKWARD,false,1,Tuple{Int}},Vector{T},Vector{T}}
_fft_worktype(::Val{:r2c}, ::Type{T}, ::Type{Complex{T}}) where {T} =
    _FFTWorkspace{FFTW.rFFTWPlan{T,FFTW.FORWARD,false,1,Tuple{Int}},Vector{T},Vector{Complex{T}}}
_fft_worktype(::Val{:c2r}, ::Type{Complex{T}}, ::Type{T}) where {T} =
    _FFTWorkspace{FFTW.rFFTWPlan{Complex{T},FFTW.BACKWARD,false,1,Tuple{Int}},Vector{Complex{T}},Vector{T}}

function _fft_exec(::Val{Kind}, n::Int, x::AbstractVector, ::Type{Tin},
                   ::Type{Tout}, threading::Bool=_execution_threading()) where {Kind,Tin,Tout}
    parity = real(Tin) === Float64 && _fft_matlab_batching()
    cache = _fft_workspace_cache()
    points = threading ? n : 0
    work, key = _fft_lease(cache, (real(Tin), Kind, n), points,
                           _fft_worktype(Val(Kind), Tin, Tout), real(Tin); parity) do
        _fft_plan_buffers(Val(Kind), n, Tin, Tout)
    end
    try
        return _fft_apply!(work, x)::Vector{Tout}
    finally
        _fft_return(cache, key, work)
    end
end

"""Unnormalized complex DFT of a vector; `sign = -1` forward, `+1` backward."""
function _fft_c2c(x::AbstractVector, sign::Integer, threading::Bool=_execution_threading())
    n = length(x)
    n == 0 && return ComplexF64[]
    return _fft_exec(sign < 0 ? Val(:fwd) : Val(:bwd), n, x, ComplexF64, ComplexF64, threading)
end

"""Forward real-to-complex DFT of a real vector: the first `n÷2+1` coefficients."""
function _fft_r2c(x::AbstractVector{<:Real}, threading::Bool=_execution_threading())
    n = length(x)
    n == 0 && return ComplexF64[]
    return _fft_exec(Val(:r2c), n, x, Float64, ComplexF64, threading)
end

"""Unnormalized complex-to-real inverse DFT of length `n` from the first
`n÷2+1` coefficients `y` (the rest are implied by conjugate symmetry)."""
function _fft_c2r(y::AbstractVector, n::Integer, threading::Bool=_execution_threading())
    n == 0 && return Float64[]
    h = n ÷ 2 + 1
    half = view(y, 1:h)
    if ispow2(n) && !_fft_matlab_batching()
        # The complex plan reproduces MATLAB's chopping decisions more
        # often on power-of-two grids with Julia's bundled FFTW.
        full = Vector{ComplexF64}(undef, n)
        full[1:h] = half
        for k in h+1:n
            full[k] = conj(half[n-k+2])
        end
        return real.(_fft_c2c(full, 1, threading))
    end
    return _fft_exec(Val(:c2r), Int(n), half, ComplexF64, Float64, threading)
end

# --------------------------------------------------- MATLAB fft / ifft ----
function _mfft_col(x::AbstractVector, threading::Bool=_execution_threading())
    n = length(x)
    if eltype(x) <: Real
        half = _fft_r2c(x, threading)
        out = Vector{ComplexF64}(undef, n)
        h = length(half)
        out[1:h] .= half
        for k in h+1:n
            out[k] = conj(half[n-k+2])
        end
        return out
    end
    return _fft_c2c(x, -1, threading)
end

_fft_isconjsym(x::AbstractVector) = begin
    n = length(x)
    n == 0 && return true
    imag(x[1]) == 0 || return false
    for k in 2:n
        x[k] == conj(x[n-k+2]) || return false
    end
    true
end

"""
    mfft(x)
    mfft(x, n)
    mfft(x, n, dim)

MATLAB `fft(x)`, `fft(x, n)`, `fft(x, n, dim)` (n = `nothing` for MATLAB `[]`).
Vectors (and 1xm rows when `dim` is not given) are transformed as vectors;
matrices are transformed along the requested dimension. Real input -> r2c
(MATLAB's choice). The result is real if all imaginary parts are zero,
except that an unchanged length-one transform preserves input storage.
"""
function mfft(x::AbstractVecOrMat, n = nothing, dim = nothing)
    threading = _execution_threading()
    x = _fft_prep(_fft_pack_axes(x))
    dim === nothing && (dim = (x isa AbstractMatrix && size(x, 1) == 1) ? 2 : 1)
    dim == 2 && return permutedims(_mfft_transform(permutedims(x), n, threading))
    return _mfft_transform(x, n, threading)
end

function _mfft_transform(x, n, threading)
    input_length = size(x, 1)
    x = _fft_pad(x, n)
    size(x, 1) == 1 && return input_length == 1 ? x : narrowreal(x)
    return narrowreal(x isa AbstractVector ? _mfft_col(x, threading) : _mfft_matrix(x, threading))
end

function _mfft_matrix(x::AbstractMatrix, threading)
    out = Matrix{ComplexF64}(undef, size(x))
    N, k = size(x)
    kb = N > 0 ? _fft_nbatch(k) : 0
    if kb > 0
        batch = Matrix{eltype(x)}(view(x, :, 1:kb))
        planner = eltype(x) <: Real ? FFTW.plan_rfft : FFTW.plan_fft
        plan = planner(batch, 1)
        if eltype(x) <: Real
            half = plan * batch
            h = size(half, 1)
            out[1:h, 1:kb] = half
            for j in 1:kb, r in h+1:N
                out[r, j] = conj(half[N-r+2, j])
            end
        else
            out[:, 1:kb] = plan * batch
        end
    end
    for j in kb+1:k
        out[:, j] = _mfft_col(view(x, :, j), threading)
    end
    return out
end

"""
    mifft(x)
    mifft(x, n)
    mifft(x, n, dim)
    mifft(x, ..., "symmetric")

MATLAB `ifft`.  If every vector along the transformed dimension is conjugate
symmetric (or "symmetric" is given), a complex-to-real transform is used and
the result is real; otherwise c2c.  The result is divided by n afterwards.
An unchanged length-one transform preserves input storage unless "symmetric"
is given.
"""
function mifft(x::AbstractVecOrMat, args...)
    threading = _execution_threading()
    sym = false
    n = nothing
    dim = nothing
    positional = 0
    for v in args
        if v isa AbstractString
            lowercase(v) == "symmetric" ? (sym = true) :
                lowercase(v) == "nonsymmetric" ? (sym = false) :
                cheb_error("MATLAB:ifft:badFlag", "Unknown ifft flag '$v'.")
        else
            positional += 1
            if positional == 1
                n = v
            elseif positional == 2
                dim = v
            end
        end
    end
    x = _fft_prep(_fft_pack_axes(x))
    dim === nothing && (dim = (x isa AbstractMatrix && size(x, 1) == 1) ? 2 : 1)
    dim == 2 && return permutedims(_mifft_transform(permutedims(x), n, sym, threading))
    return _mifft_transform(x, n, sym, threading)
end

function _mifft_transform(x, n, sym, threading)
    input_length = size(x, 1)
    x = _fft_pad(x, n)
    N = size(x, 1)
    if N == 1
        return sym ? real.(x) : input_length == 1 ? x : narrowreal(x)
    end
    if x isa AbstractVector
        return sym || _fft_isconjsym(x) ? _fft_c2r(x, N, threading) ./ N :
                                          _fft_c2c(x, 1, threading) ./ N
    end
    return sym || all(_fft_isconjsym, eachcol(x)) ? _mifft_matrix(x, Float64, threading) :
                                                  _mifft_matrix(x, ComplexF64, threading)
end

function _mifft_matrix(x::AbstractMatrix, ::Type{T}, threading) where {T<:Union{Float64,ComplexF64}}
    N, k = size(x)
    out = Matrix{T}(undef, N, k)
    kb = N > 0 ? _fft_nbatch(k) : 0
    if kb > 0
        batch = Matrix{ComplexF64}(view(x, :, 1:kb))
        if T === Float64
            half = view(batch, 1:N÷2+1, :)
            dest = view(out, :, 1:kb)
            plan = _fft_destructive_c2r_plan(half, dest)
            mul!(dest, plan, half)
            dest ./= N
        else
            plan = FFTW.plan_bfft(batch, 1)
            out[:, 1:kb] = (plan * batch) ./ N
        end
    end
    for j in kb+1:k
        col = view(x, :, j)
        out[:, j] = T === Float64 ? _fft_c2r(col, N, threading) ./ N :
                                   _fft_c2c(col, 1, threading) ./ N
    end
    return out
end

# Pack offset inputs in axis order before the transform indexes from one.
_fft_pack_axes(x) = Base.has_offset_axes(x) ? collect(x) : x

# Keep the input's real or complex storage when choosing the FFT plan.
_fft_prep(x::AbstractVecOrMat{<:Real}) = Float64.(x)
_fft_prep(x::AbstractVecOrMat{<:Complex}) = ComplexF64.(x)
_fft_prep(x::AbstractVecOrMat) = all(v -> v isa Real, x) ? Float64.(x) : ComplexF64.(x)

# MATLAB fft(x, n): truncate or zero-pad along dim 1.
function _fft_pad(x::AbstractVecOrMat, n)
    (n === nothing || (n isa AbstractArray && isempty(n))) && return x
    n = Int(n)
    m = size(x, 1)
    n == m && return x
    if n < m
        return x isa AbstractVector ? x[1:n] : x[1:n, :]
    end
    z = zeros(eltype(x), n - m, size(x, 2))
    return x isa AbstractVector ? [x; zeros(eltype(x), n - m)] : [x; z]
end
