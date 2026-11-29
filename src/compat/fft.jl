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
#   * Matrices are transformed one column at a time (MATLAB's matrix fft is
#     bitwise equal to per-column fft; FFTW's batched plans are not).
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
    plan_c2c::Ptr{Cvoid}
    plan_r2c::Ptr{Cvoid}
    plan_c2r::Ptr{Cvoid}
    execute::Ptr{Cvoid}
    destroy::Ptr{Cvoid}
    malloc::Ptr{Cvoid}
    free::Ptr{Cvoid}
end

const _FFTLIB = Ref{Union{Nothing,_FFTWLib}}(nothing)
const _FFTW_ESTIMATE = UInt32(1 << 6)

"""
    use_fftw_library(path)
    use_fftw_library(nothing)

Route all Chebfun FFTs through the FFTW 3 shared library at `path` (planned
with FFTW_ESTIMATE, one column at a time, on SIMD-aligned buffers, as MATLAB
does).  With an FFTW 3.3.8 build configured `--enable-sse2 --enable-avx` (what
MATLAB R2025a uses) Chebfun.jl reproduces MATLAB's FFTs, and hence lengths
and coefficients of adaptive constructions, bit for bit.  `nothing` restores
the default backend (FFTW.jl).  Returns the previous library path or `nothing`.
"""
function use_fftw_library(path::AbstractString)
    old = _FFTLIB[] === nothing ? nothing : _FFTLIB[].path
    h = _Libdl.dlopen(path)
    s(name) = _Libdl.dlsym(h, name)
    _FFTLIB[] = _FFTWLib(String(path), h, s(:fftw_plan_dft_1d), s(:fftw_plan_dft_r2c_1d),
                         s(:fftw_plan_dft_c2r_1d), s(:fftw_execute), s(:fftw_destroy_plan),
                         s(:fftw_malloc), s(:fftw_free))
    return old
end
function use_fftw_library(::Nothing)
    old = _FFTLIB[] === nothing ? nothing : _FFTLIB[].path
    _FFTLIB[] = nothing
    return old
end

"""Path of the FFTW library in use by `mfft`/`mifft` (`nothing` = FFTW.jl)."""
fftw_library() = _FFTLIB[] === nothing ? nothing : _FFTLIB[].path

# Aligned scratch buffer from the external library (fftw_malloc).
function _fftw_buf(L::_FFTWLib, ::Type{T}, n::Integer) where {T}
    p = ccall(L.malloc, Ptr{Cvoid}, (Csize_t,), max(n, 1) * sizeof(T))
    p == C_NULL && throw(OutOfMemoryError())
    return Ptr{T}(p)
end
_fftw_free(L::_FFTWLib, p::Ptr) = ccall(L.free, Cvoid, (Ptr{Cvoid},), p)

# ---------------------------------------------------- column primitives ----
"""Unnormalized complex DFT of a vector; `sign = -1` forward, `+1` backward."""
function _fft_c2c(x::AbstractVector, sign::Integer)
    xin = Vector{ComplexF64}(x)
    n = length(xin)
    n == 0 && return xin
    L = _FFTLIB[]
    if L === nothing
        return sign < 0 ? FFTW.fft(xin) : FFTW.bfft(xin)
    end
    pin = _fftw_buf(L, ComplexF64, n)
    pout = _fftw_buf(L, ComplexF64, n)
    out = Vector{ComplexF64}(undef, n)
    try
        p = ccall(L.plan_c2c, Ptr{Cvoid}, (Cint, Ptr{ComplexF64}, Ptr{ComplexF64}, Cint, Cuint),
                  n, pin, pout, sign, _FFTW_ESTIMATE)
        unsafe_copyto!(pin, pointer(xin), n)
        ccall(L.execute, Cvoid, (Ptr{Cvoid},), p)
        ccall(L.destroy, Cvoid, (Ptr{Cvoid},), p)
        unsafe_copyto!(pointer(out), pout, n)
    finally
        _fftw_free(L, pin)
        _fftw_free(L, pout)
    end
    return out
end

"""Forward real-to-complex DFT of a real vector: the first `n÷2+1` coefficients."""
function _fft_r2c(x::AbstractVector{<:Real})
    xin = Vector{Float64}(x)
    n = length(xin)
    n == 0 && return ComplexF64[]
    L = _FFTLIB[]
    L === nothing && return FFTW.rfft(xin)
    h = n ÷ 2 + 1
    pin = _fftw_buf(L, Float64, n)
    pout = _fftw_buf(L, ComplexF64, h)
    out = Vector{ComplexF64}(undef, h)
    try
        p = ccall(L.plan_r2c, Ptr{Cvoid}, (Cint, Ptr{Float64}, Ptr{ComplexF64}, Cuint),
                  n, pin, pout, _FFTW_ESTIMATE)
        unsafe_copyto!(pin, pointer(xin), n)
        ccall(L.execute, Cvoid, (Ptr{Cvoid},), p)
        ccall(L.destroy, Cvoid, (Ptr{Cvoid},), p)
        unsafe_copyto!(pointer(out), pout, h)
    finally
        _fftw_free(L, pin)
        _fftw_free(L, pout)
    end
    return out
end

"""Unnormalized complex-to-real inverse DFT of length `n` from the first
`n÷2+1` coefficients `y` (the rest are implied by conjugate symmetry)."""
function _fft_c2r(y::AbstractVector, n::Integer)
    h = n ÷ 2 + 1
    yin = Vector{ComplexF64}(y[1:h])
    n == 0 && return Float64[]
    L = _FFTLIB[]
    if L === nothing
        # FFTW.jl (3.3.11) cannot reproduce MATLAB's c2r bits anyway; for
        # power-of-2 lengths (chebtech2 grids) the real part of a c2c
        # transform reproduces MATLAB's chopping decisions more often.
        if ispow2(n)
            full = Vector{ComplexF64}(undef, n)
            full[1:h] = yin
            for k in h+1:n
                full[k] = conj(yin[n-k+2])
            end
            return real.(FFTW.bfft(full))
        end
        return FFTW.brfft(yin, n)
    end
    pin = _fftw_buf(L, ComplexF64, h)
    pout = _fftw_buf(L, Float64, n)
    out = Vector{Float64}(undef, n)
    try
        p = ccall(L.plan_c2r, Ptr{Cvoid}, (Cint, Ptr{ComplexF64}, Ptr{Float64}, Cuint),
                  n, pin, pout, _FFTW_ESTIMATE)
        unsafe_copyto!(pin, pointer(yin), h)   # c2r destroys its input: copy after planning
        ccall(L.execute, Cvoid, (Ptr{Cvoid},), p)
        ccall(L.destroy, Cvoid, (Ptr{Cvoid},), p)
        unsafe_copyto!(pointer(out), pout, n)
    finally
        _fftw_free(L, pin)
        _fftw_free(L, pout)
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
matrices column by column.  Real input -> r2c (MATLAB's choice).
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
    for j in axes(x, 2)
        out[:, j] = _mfft_col(view(x, :, j))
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
    if sym || all(_fft_isconjsym, cols)
        res = [_fft_c2r(c, N) ./ N for c in cols]
        return x isa AbstractVector ? res[1] : reduce(hcat, res; init = zeros(N, 0))
    end
    res = [_fft_c2c(c, 1) ./ N for c in cols]
    return x isa AbstractVector ? res[1] : reduce(hcat, res; init = zeros(ComplexF64, N, 0))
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
