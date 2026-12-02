# MATLAB-semantics FFTs with a switchable FFTW backend.
#
# All FFTs in Chebfun.jl must go through `mfft` / `mifft` (or the column
# primitives `_fft_c2c`, `_fft_r2c`, `_fft_c2r` below), never through
# FFTW.jl directly.  They reproduce what MATLAB does:
#
#   * fft of REAL data uses a real-to-complex transform (r2c) and fills the
#     other half of the spectrum by conjugate symmetry; fft of complex data
#     uses a complex-to-complex transform.  (A c2c transform of real data,
#     `fft(complex(x))`, does not give MATLAB's bits.)
#   * ifft of data that is conjugate symmetric along the transformed
#     dimension uses a complex-to-real transform and returns a REAL array;
#     otherwise c2c.  The result is divided by n afterwards.
#   * With MATLAB's library, matrix transforms follow single-thread
#     MATLAB's batching. Other backends work one column at a time.
#   * Plans use FFTW_ESTIMATE.
#
# Bitwise agreement with MATLAB needs the same FFTW build as MATLAB:
# MATLAB R2025a ships FFTW 3.3.8 configured with sse2+avx (`version('-fftw')`
# prints "fftw-3.3.8-sse2-avx"); Julia's FFTW_jll is 3.3.11 with more SIMD
# kernels, which differs in the last bits.  `use_fftw_library(path)` routes
# all Chebfun FFTs through another libfftw3 (e.g. an FFTW 3.3.8 build
# configured `--enable-sse2 --enable-avx`, or MATLAB's own libmwfftw3.so.3
# for validation on a machine with MATLAB).  Default: FFTW.jl.

const _Libdl = Base.Libc.Libdl

struct _FFTWLib
    path::String
    handle::Ptr{Cvoid}
    matlab_batch::Bool
    bundled::Bool
    plan_c2c::Ptr{Cvoid}
    plan_r2c::Ptr{Cvoid}
    plan_c2r::Ptr{Cvoid}
    execute::Ptr{Cvoid}
    destroy::Ptr{Cvoid}
    malloc::Ptr{Cvoid}
    free::Ptr{Cvoid}
    many_c2c::Ptr{Cvoid}
    many_r2c::Ptr{Cvoid}
    many_c2r::Ptr{Cvoid}
end

const _FFTLIB = Ref{Union{Nothing,_FFTWLib}}(nothing)
const _PLANLOCK = ReentrantLock()
const _FFTW_ESTIMATE = UInt32(1 << 6)

"""
    use_fftw_library(path)
    use_fftw_library(nothing)

Route all Chebfun FFTs through the FFTW 3 shared library at `path`, using
FFTW_ESTIMATE on SIMD-aligned buffers. MATLAB's `libmwfftw3` also enables
single-thread R2025a matrix batching. `nothing` restores the default backend
(FFTW.jl). Returns the previous library path or `nothing`.
"""
function use_fftw_library(path::AbstractString)
    h = _Libdl.dlopen(path)
    L = try
        s(name) = _Libdl.dlsym(h, name)
        name = basename(realpath(_Libdl.dlpath(h)))
        matlab_batch = occursin(r"^(?:lib)?mwfftw3\."i, name)
        bundled = !matlab_batch && h == _Libdl.dlopen(FFTW.libfftw3)
        _FFTWLib(String(path), h, matlab_batch, bundled, s(:fftw_plan_dft_1d),
                 s(:fftw_plan_dft_r2c_1d), s(:fftw_plan_dft_c2r_1d), s(:fftw_execute), s(:fftw_destroy_plan),
                 s(:fftw_malloc), s(:fftw_free), s(:fftw_plan_many_dft),
                 s(:fftw_plan_many_dft_r2c), s(:fftw_plan_many_dft_c2r))
    catch
        _Libdl.dlclose(h)
        rethrow()
    end
    return lock(_PLANLOCK) do
        old = fftw_library()
        filter!(kv -> first(kv.first) !== :ext, _PLANCACHE)
        _FFTLIB[] = L
        old
    end
end
function use_fftw_library(::Nothing)
    return lock(_PLANLOCK) do
        old = fftw_library()
        _FFTLIB[] = nothing
        old
    end
end

"""Path of the FFTW library in use by `mfft`/`mifft` (`nothing` = FFTW.jl)."""
fftw_library() = lock(_PLANLOCK) do
    L = _FFTLIB[]
    L === nothing ? nothing : L.path
end

# Aligned scratch buffer from the external library (fftw_malloc).
function _fftw_buf(L::_FFTWLib, ::Type{T}, n::Integer) where {T}
    p = ccall(L.malloc, Ptr{Cvoid}, (Csize_t,), max(n, 1) * sizeof(T))
    p == C_NULL && throw(OutOfMemoryError())
    return Ptr{T}(p)
end
_fftw_free(L::_FFTWLib, p::Ptr) = ccall(L.free, Cvoid, (Ptr{Cvoid},), p)

# ---------------------------------------------------- column primitives ----
# One FFTW plan (and one pair of aligned buffers) per (backend, kind, length)
# is created on first use and reused: planning is FFTW_ESTIMATE, so a reused
# plan computes exactly what a fresh plan would, and matrices transformed
# column by column cost one plan instead of one per column.
const _PLANCACHE = Dict{Any,Any}()

function _jl_plan(kind::Symbol, n::Int)
    get!(_PLANCACHE, (:jl, kind, n)) do
        if kind === :fwd || kind === :bwd
            b = Vector{ComplexF64}(undef, n)
            (kind === :fwd ? FFTW.plan_fft(b) : FFTW.plan_bfft(b), b, Vector{ComplexF64}(undef, n))
        elseif kind === :r2c
            b = Vector{Float64}(undef, n)
            (FFTW.plan_rfft(b), b, Vector{ComplexF64}(undef, n ÷ 2 + 1))
        else # :c2r
            b = Vector{ComplexF64}(undef, n ÷ 2 + 1)
            (FFTW.plan_brfft(b, n), b, Vector{Float64}(undef, n))
        end
    end
end

function _ext_plan(L::_FFTWLib, kind::Symbol, n::Int)
    get!(_PLANCACHE, (:ext, L.path, kind, n)) do
        h = n ÷ 2 + 1
        if kind === :fwd || kind === :bwd
            pin = _fftw_buf(L, ComplexF64, n); pout = _fftw_buf(L, ComplexF64, n)
            p = ccall(L.plan_c2c, Ptr{Cvoid}, (Cint, Ptr{ComplexF64}, Ptr{ComplexF64}, Cint, Cuint),
                      n, pin, pout, kind === :fwd ? -1 : 1, _FFTW_ESTIMATE)
            (p, pin, pout)
        elseif kind === :r2c
            pin = _fftw_buf(L, Float64, n); pout = _fftw_buf(L, ComplexF64, h)
            p = ccall(L.plan_r2c, Ptr{Cvoid}, (Cint, Ptr{Float64}, Ptr{ComplexF64}, Cuint),
                      n, pin, pout, _FFTW_ESTIMATE)
            (p, pin, pout)
        else # :c2r
            pin = _fftw_buf(L, ComplexF64, h); pout = _fftw_buf(L, Float64, n)
            p = ccall(L.plan_c2r, Ptr{Cvoid}, (Cint, Ptr{ComplexF64}, Ptr{Float64}, Cuint),
                      n, pin, pout, _FFTW_ESTIMATE)
            (p, pin, pout)
        end
    end
end

# Execute the cached plan of `kind` and length n on `x` (length nin).
function _fft_exec(kind::Symbol, n::Int, x::AbstractVector, ::Type{Tin}, ::Type{Tout},
                   nin::Int, nout::Int) where {Tin,Tout}
    xin = Vector{Tin}(x)
    out = Vector{Tout}(undef, nout)
    lock(_PLANLOCK) do
        L = _FFTLIB[]
        if L === nothing
            p, b, o = _jl_plan(kind, n)
            copyto!(b, xin)
            LinearAlgebra.mul!(o, p, b)
            copyto!(out, o)
        else
            p, pin, pout = _ext_plan(L, kind, n)
            unsafe_copyto!(pin, pointer(xin), nin)
            ccall(L.execute, Cvoid, (Ptr{Cvoid},), p)
            unsafe_copyto!(pointer(out), pout, nout)
        end
    end
    return out
end

"""Unnormalized complex DFT of a vector; `sign = -1` forward, `+1` backward."""
function _fft_c2c(x::AbstractVector, sign::Integer)
    n = length(x)
    n == 0 && return ComplexF64[]
    return _fft_exec(sign < 0 ? :fwd : :bwd, n, x, ComplexF64, ComplexF64, n, n)
end

"""Forward real-to-complex DFT of a real vector: the first `n÷2+1` coefficients."""
function _fft_r2c(x::AbstractVector{<:Real})
    n = length(x)
    n == 0 && return ComplexF64[]
    return _fft_exec(:r2c, n, x, Float64, ComplexF64, n, n ÷ 2 + 1)
end

"""Unnormalized complex-to-real inverse DFT of length `n` from the first
`n÷2+1` coefficients `y` (the rest are implied by conjugate symmetry)."""
function _fft_c2r(y::AbstractVector, n::Integer)
    n == 0 && return Float64[]
    h = n ÷ 2 + 1
    yin = Vector{ComplexF64}(y[1:h])
    return lock(_PLANLOCK) do
        L = _FFTLIB[]
        if ispow2(n) && (L === nothing || L.bundled)
            # With Julia's bundled FFTW, the real part of a c2c transform
            # reproduces MATLAB's chopping decisions more often on these
            # power-of-two grids. Use it even when selected by path.
            full = Vector{ComplexF64}(undef, n)
            full[1:h] = yin
            for k in h+1:n
                full[k] = conj(yin[n-k+2])
            end
            return real.(_fft_c2c(full, 1))
        end
        # (c2r destroys its input buffer; it is refilled on every call.)
        return _fft_exec(:c2r, Int(n), yin, ComplexF64, Float64, h, Int(n))
    end
end

# ------------------------------------------------------- batched columns ----
# Single-thread MATLAB R2025a transforms an n x k matrix with k >= 4 by one
# batched FFTW plan (plan_many, stride 1, distance n) over the first
# 4*floor(k/4) columns. It transforms the remaining k mod 4 columns separately.
# Batched and single plans differ in the last bits. Use this grouping with
# MATLAB's library, as verified by bitwise comparison with MATLAB.
# Callers hold _PLANLOCK from this decision through the last column.
function _fft_matlab_batching()
    L = _FFTLIB[]
    return L !== nothing && L.matlab_batch
end
_fft_nbatch(k::Integer) = _fft_matlab_batching() ? 4 * (k ÷ 4) : 0

function _ext_plan_many(L::_FFTWLib, kind::Symbol, n::Int, hm::Int, pin::Ptr, pout::Ptr)
    nr = Ref(Cint(n))
    if kind === :fwd || kind === :bwd
        return ccall(L.many_c2c, Ptr{Cvoid},
                     (Cint, Ptr{Cint}, Cint, Ptr{ComplexF64}, Ptr{Cint}, Cint, Cint,
                      Ptr{ComplexF64}, Ptr{Cint}, Cint, Cint, Cint, Cuint),
                     1, nr, hm, pin, C_NULL, 1, n, pout, C_NULL, 1, n,
                     kind === :fwd ? -1 : 1, _FFTW_ESTIMATE)
    elseif kind === :r2c
        return ccall(L.many_r2c, Ptr{Cvoid},
                     (Cint, Ptr{Cint}, Cint, Ptr{Float64}, Ptr{Cint}, Cint, Cint,
                      Ptr{ComplexF64}, Ptr{Cint}, Cint, Cint, Cuint),
                     1, nr, hm, pin, C_NULL, 1, n, pout, C_NULL, 1, n, _FFTW_ESTIMATE)
    else # :c2r
        return ccall(L.many_c2r, Ptr{Cvoid},
                     (Cint, Ptr{Cint}, Cint, Ptr{ComplexF64}, Ptr{Cint}, Cint, Cint,
                      Ptr{Float64}, Ptr{Cint}, Cint, Cint, Cuint),
                     1, nr, hm, pin, C_NULL, 1, n, pout, C_NULL, 1, n, _FFTW_ESTIMATE)
    end
end

# Run the batched plan of `kind` on the n x hm matrix X; returns an n x hm
# matrix (for :r2c only the first n÷2+1 rows of each column are meaningful).
function _fft_exec_many(kind::Symbol, X::AbstractMatrix)
    n, hm = size(X)
    Tin = kind === :r2c ? Float64 : ComplexF64
    Tout = kind === :c2r ? Float64 : ComplexF64
    xin = Matrix{Tin}(X)
    out = Matrix{Tout}(undef, n, hm)
    lock(_PLANLOCK) do
        L = _FFTLIB[]
        # These buffers can be tensor-sized. Release them after each transform.
        pin = _fftw_buf(L, Tin, n * hm)
        pout = Ptr{Tout}(C_NULL)
        plan = C_NULL
        try
            pout = _fftw_buf(L, Tout, n * hm)
            plan = _ext_plan_many(L, kind, n, hm, pin, pout)
            plan == C_NULL && error("FFTW could not create a batched plan.")
            GC.@preserve xin out begin
                unsafe_copyto!(pin, pointer(xin), n * hm)
                ccall(L.execute, Cvoid, (Ptr{Cvoid},), plan)
                unsafe_copyto!(pointer(out), pout, n * hm)
            end
        finally
            plan == C_NULL || ccall(L.destroy, Cvoid, (Ptr{Cvoid},), plan)
            pout == C_NULL || _fftw_free(L, pout)
            _fftw_free(L, pin)
        end
    end
    return out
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
(MATLAB's choice).
"""
function mfft(x::AbstractVecOrMat, n = nothing, dim = nothing)
    x = _fft_prep(x)
    dim === nothing && (dim = (x isa AbstractMatrix && size(x, 1) == 1) ? 2 : 1)
    dim == 2 && return permutedims(mfft(permutedims(x), n, 1))
    x = _fft_pad(x, n)
    if x isa AbstractVector
        return _mfft_col(x)
    end
    out = Matrix{ComplexF64}(undef, size(x))
    lock(_PLANLOCK) do
        N, k = size(x)
        kb = N > 0 ? _fft_nbatch(k) : 0
        if kb > 0
            if eltype(x) <: Real
                Y = _fft_exec_many(:r2c, view(x, :, 1:kb))
                h = N ÷ 2 + 1
                for j in 1:kb
                    out[1:h, j] = view(Y, 1:h, j)
                    for r in h+1:N
                        out[r, j] = conj(Y[N-r+2, j])
                    end
                end
            else
                out[:, 1:kb] = _fft_exec_many(:fwd, view(x, :, 1:kb))
            end
        end
        for j in kb+1:k
            out[:, j] = _mfft_col(view(x, :, j))
        end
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
    x = _fft_pad(x, n)
    cols = x isa AbstractVector ? [x] : [view(x, :, j) for j in axes(x, 2)]
    N = size(x, 1)
    symm = sym || all(_fft_isconjsym, cols)
    x isa AbstractVector && return symm ? _fft_c2r(x, N) ./ N : _fft_c2c(x, 1) ./ N
    k = size(x, 2)
    out = Matrix{symm ? Float64 : ComplexF64}(undef, N, k)
    lock(_PLANLOCK) do
        kb = N > 0 ? _fft_nbatch(k) : 0
        if kb > 0
            out[:, 1:kb] = _fft_exec_many(symm ? :c2r : :bwd, view(x, :, 1:kb)) ./ N
        end
        for j in kb+1:k
            out[:, j] = symm ? _fft_c2r(cols[j], N) ./ N : _fft_c2c(cols[j], 1) ./ N
        end
    end
    return out
end

# Float64 / ComplexF64 storage; complex data with zero imaginary part stays
# complex (MATLAB keeps the complex attribute of an explicitly complex array).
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
