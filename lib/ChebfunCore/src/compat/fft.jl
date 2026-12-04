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

# Task scheduling dominates the cost of short FFTs. In the FFTW ESTIMATE
# size sweep, 16 threads first sped up all transform kinds at 2^17 points.
const _FFT_THREAD_THRESHOLD = 1 << 17
const _FFT_UNSPECIFIED_THREADS = typemin(Int)

# Reuse the estimate plan and its work buffers for each length and thread count.
# The unspecified count keys plans for the legacy FFTW 3.3.8 backend.
# Hold the cache lock through execution and the output copy. FFTW plans
# contain process-local pointers, so on Julia 1.11 use fresh plans.
const _PLANLOCK = ReentrantLock()
@static if VERSION >= v"1.12"
    const _fft_plan_cache = Base.OncePerProcess(Dict{Tuple{Symbol,Int,Int},Tuple})
else
    _fft_plan_cache() = nothing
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

function _fft_plan_buffers(kind, n, ::Type{Tin}, ::Type{Tout}, num_threads) where {Tin,Tout}
    h = n ÷ 2 + 1
    input = Vector{Tin}(undef, kind === :c2r ? h : n)
    output = Vector{Tout}(undef, kind === :r2c ? h : n)
    plan = if kind === :fwd
        FFTW.plan_fft(input; num_threads)
    elseif kind === :bwd
        FFTW.plan_bfft(input; num_threads)
    elseif kind === :r2c
        FFTW.plan_rfft(input; num_threads)
    elseif _fft_matlab_batching()
        _fft_destructive_c2r_plan(input, output)
    else
        FFTW.plan_brfft(input, n; num_threads)
    end
    return plan, input, output
end

function _fft_exec(kind::Symbol, n::Int, x::AbstractVector, ::Type{Tin},
                   ::Type{Tout}) where {Tin,Tout}
    # FFTW.jl's per-plan thread option queries the current planner setting.
    # FFTW 3.3.8 (the single-threaded MATLAB parity backend) lacks that API.
    supports_plan_threads = FFTW.fftw_provider != "fftw" || FFTW.version >= v"3.3.9"
    use_configured_threads = supports_plan_threads && n >= _FFT_THREAD_THRESHOLD
    default_threads = supports_plan_threads ? 1 : _FFT_UNSPECIFIED_THREADS
    cache = _fft_plan_cache()
    if cache !== nothing
        result = lock(_PLANLOCK) do
            # Read the current count without waiting for the planner. A
            # scoped FFTW setting may hold that lock while awaiting this task.
            num_threads = use_configured_threads ? Int(FFTW.get_num_threads()) : default_threads
            buffers = get(cache, (kind, n, num_threads), nothing)
            if buffers === nothing && use_configured_threads
                if trylock(FFTW.fftwlock)
                    unlock(FFTW.fftwlock)
                else
                    best = 0
                    for ((cached_kind, cached_n, cached_threads), candidate) in cache
                        if cached_kind === kind && cached_n == n && best < cached_threads < num_threads
                            best = cached_threads
                            buffers = candidate
                        end
                    end
                end
            end
            buffers === nothing && return nothing
            plan, input, output = buffers
            copyto!(input, x)
            mul!(output, plan, input)
            return copy(output)::Vector{Tout}
        end
        result === nothing || return result
    end

    # Plan outside the cache lock so an FFTW thread-setting scope can call
    # this code while a different task is waiting for FFTW's planner lock.
    planning_threads, planned = if use_configured_threads
        lock(FFTW.fftwlock) do
            # Read the count again so the cache key matches the newly made plan.
            threads = Int(FFTW.get_num_threads())
            threads, _fft_plan_buffers(kind, n, Tin, Tout, nothing)
        end
    else
        default_threads, _fft_plan_buffers(kind, n, Tin, Tout, supports_plan_threads ? 1 : nothing)
    end
    plan, input, output = planned
    copyto!(input, x)
    mul!(output, plan, input)
    cache === nothing && return output::Vector{Tout}
    result = copy(output)::Vector{Tout}
    lock(_PLANLOCK) do
        get!(cache, (kind, n, planning_threads), planned)
    end
    return result
end

"""Unnormalized complex DFT of a vector; `sign = -1` forward, `+1` backward."""
function _fft_c2c(x::AbstractVector, sign::Integer)
    n = length(x)
    n == 0 && return ComplexF64[]
    return _fft_exec(sign < 0 ? :fwd : :bwd, n, x, ComplexF64, ComplexF64)
end

"""Forward real-to-complex DFT of a real vector: the first `n÷2+1` coefficients."""
function _fft_r2c(x::AbstractVector{<:Real})
    n = length(x)
    n == 0 && return ComplexF64[]
    return _fft_exec(:r2c, n, x, Float64, ComplexF64)
end

"""Unnormalized complex-to-real inverse DFT of length `n` from the first
`n÷2+1` coefficients `y` (the rest are implied by conjugate symmetry)."""
function _fft_c2r(y::AbstractVector, n::Integer)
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
        return real.(_fft_c2c(full, 1))
    end
    return _fft_exec(:c2r, Int(n), half, ComplexF64, Float64)
end

# --------------------------------------------------- MATLAB fft / ifft ----
function _mfft_col(x::AbstractVector)
    n = length(x)
    if eltype(x) <: Real
        half = _fft_r2c(x)
        out = Vector{ComplexF64}(undef, n)
        h = length(half)
        out[1:h] .= half
        for k in h+1:n
            out[k] = conj(half[n-k+2])
        end
        return out
    end
    return _fft_c2c(x, -1)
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
    x = _fft_prep(x)
    dim === nothing && (dim = (x isa AbstractMatrix && size(x, 1) == 1) ? 2 : 1)
    dim == 2 && return permutedims(mfft(permutedims(x), n, 1))
    input_length = size(x, 1)
    x = _fft_pad(x, n)
    size(x, 1) == 1 && return input_length == 1 ? x : narrowreal(x)
    if x isa AbstractVector
        return narrowreal(_mfft_col(x))
    end
    out = Matrix{ComplexF64}(undef, size(x))
    N, k = size(x)
    kb = N > 0 ? _fft_nbatch(k) : 0
    if kb > 0
        if eltype(x) <: Real
            half = FFTW.rfft(Matrix{Float64}(view(x, :, 1:kb)), 1)
            h = size(half, 1)
            out[1:h, 1:kb] = half
            for j in 1:kb, r in h+1:N
                out[r, j] = conj(half[N-r+2, j])
            end
        else
            out[:, 1:kb] = FFTW.fft(Matrix{ComplexF64}(view(x, :, 1:kb)), 1)
        end
    end
    for j in kb+1:k
        out[:, j] = _mfft_col(view(x, :, j))
    end
    return narrowreal(out)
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
    sym = false
    a = Any[]
    for v in args
        if v isa AbstractString
            lowercase(v) == "symmetric" ? (sym = true) :
                lowercase(v) == "nonsymmetric" ? (sym = false) :
                cheb_error("MATLAB:ifft:badFlag", "Unknown ifft flag '$v'.")
        else
            push!(a, v)
        end
    end
    n = length(a) >= 1 ? a[1] : nothing
    dim = length(a) >= 2 ? a[2] : nothing
    x = _fft_prep(x)
    dim === nothing && (dim = (x isa AbstractMatrix && size(x, 1) == 1) ? 2 : 1)
    if dim == 2
        y = mifft(permutedims(x), n, 1, sym ? "symmetric" : "nonsymmetric")
        return permutedims(y)
    end
    input_length = size(x, 1)
    x = _fft_pad(x, n)
    N = size(x, 1)
    if N == 1
        return sym ? real.(x) : input_length == 1 ? x : narrowreal(x)
    end
    cols = x isa AbstractVector ? (x,) : eachcol(x)
    symm = sym || all(_fft_isconjsym, cols)
    x isa AbstractVector && return symm ? _fft_c2r(x, N) ./ N : _fft_c2c(x, 1) ./ N
    k = size(x, 2)
    out = Matrix{symm ? Float64 : ComplexF64}(undef, N, k)
    kb = N > 0 ? _fft_nbatch(k) : 0
    if kb > 0
        batch = Matrix{ComplexF64}(view(x, :, 1:kb))
        if symm
            half = view(batch, 1:N÷2+1, :)
            dest = view(out, :, 1:kb)
            mul!(dest, _fft_destructive_c2r_plan(half, dest), half)
            dest ./= N
        else
            out[:, 1:kb] = FFTW.bfft(batch, 1) ./ N
        end
    end
    for j in kb+1:k
        out[:, j] = symm ? _fft_c2r(cols[j], N) ./ N : _fft_c2c(cols[j], 1) ./ N
    end
    return out
end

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
