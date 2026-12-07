# Static methods of @chebtech1 (Chebyshev points of the 1st kind).

"""
    x = chebpts(ChebTech1, n)
    x, w, v, t = chebpts(ChebTech1, n; nargout=4)

Port of `chebtech1.chebpts`: the `n` Chebyshev points of the 1st kind in
[-1, 1] (ascending), and optionally the Clenshaw-Curtis-type quadrature
weights `w` (a Vector, MATLAB row), the barycentric weights `v` and the
angles `t` (`x = cos(t)`).
"""
function chebpts(::Type{ChebTech1}, n::Integer; nargout::Int = 1)
    T = ChebTech1
    x = _chebtech_fit_nodes(T, n, Float64)
    nargout <= 1 && return x
    if n == 0
        w = Float64[]; v = Float64[]; t = Float64[]
    elseif n == 1
        w = [2.0]; v = [1.0]; t = [pi / 2]
    else
        w = quadwts(ChebTech1, n)
        v = nargout > 2 ? barywts(ChebTech1, n) : Float64[]
        t = nargout > 3 ? angles(ChebTech1, n) : Float64[]
    end
    return x, w, v, t
end

function _chebtech_fit_nodes(::Type{ChebTech1}, n, ::Type{Float64})
    n == 0 && return Float64[]
    n == 1 && return [0.0]
    return [sin(pi * (k / (2 * n))) for k in (-n+1):2:(n-1)]
end

"""Port of `chebtech1.angles`: angles of the 1st-kind points (`x = cos(t)`)."""
angles(::Type{ChebTech1}, n::Integer) = collect((n-0.5):-1:0.5) .* pi ./ n

"""Port of `chebtech1.barywts`: barycentric weights of the 1st-kind points."""
function barywts(::Type{ChebTech1}, n::Integer)
    n == 0 && return Float64[]
    n == 1 && return [1.0]
    v = sin.((collect(n-1:-1:0) .+ 0.5) .* pi ./ n)
    h = div(n, 2)
    v[1:h] = v[end:-1:n-h+1]
    v[end-1:-2:1] = -v[end-1:-2:1]
    return v
end

"""Port of `chebtech1.quadwts`: Fejer's first rule weights (a Vector)."""
function quadwts(::Type{ChebTech1}, n::Integer)
    n == 0 && return Float64[]
    n == 1 && return [2.0]
    m = 2 ./ [1.0; 1 .- (2:2:(n-1)) .^ 2]          # Moments of T_k (even)
    if isodd(n)
        c = [m; -m[div(n + 1, 2):-1:2]]
    else
        c = [m; 0.0; -m[div(n, 2):-1:2]]
    end
    v = exp.(im .* (collect(0:n-1) .* pi ./ n))        # Rotation vector
    c = c .* v
    return real.(_ifftvec(c))
end

# Rotation weights use the original fdlibm sine and cosine kernels.
# Their rounding matches MATLAB R2025a's exp(im * theta) for these angles.
# https://netlib.org/fdlibm/k_sin.c and https://netlib.org/fdlibm/k_cos.c
#
# Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
#
# Developed at SunSoft, a Sun Microsystems, Inc. business.
# Permission to use, copy, modify, and distribute this
# software is freely granted, provided that this notice
# is preserved.
function _chebtech1_rotation(theta::Float64)
    high = UInt32(reinterpret(UInt64, abs(theta)) >> 32)
    if high <= 0x3fe921fb  # |theta| is approximately pi/4 or less.
        quadrant, x, tail = 0, theta, 0.0
    else
        quadrant, reduced = Base.Math.rem_pio2_kernel(theta)
        x, tail = reduced.hi, reduced.lo
        high = UInt32(reinterpret(UInt64, abs(x)) >> 32)
    end

    # Horner evaluation with separate multiplies and adds preserves rounding.
    z = x * x
    v = z * x
    s1 = -1.66666666666666324348e-01
    sr = 8.33333333332248946124e-03 + z * (-1.98412698298579493134e-04 +
         z * (2.75573137070700676789e-06 + z * (-2.50507602534068634195e-08 +
         z * 1.58969099521155010221e-10)))
    s = if abs(x) < 0x1p-27
        x
    elseif quadrant == 0
        x + v * (s1 + z * sr)
    else
        x - ((z * (0.5 * tail - v * sr) - tail) - v * s1)
    end

    cr = z * (4.16666666666666019037e-02 + z * (-1.38888888888741095749e-03 +
         z * (2.48015872894767294178e-05 + z * (-2.75573143513906633035e-07 +
         z * (2.08757232129817482790e-09 - z * 1.13596475577881948265e-11)))))
    correction = z * cr - x * tail
    half = 0.5 * z
    c = if high < 0x3fd33333  # |x| is approximately 0.3 or less.
        1.0 - (half - correction)
    else
        # Subtract a truncated quarter of |x| to make both subtractions exact.
        qx = high > 0x3fe90000 ? 0.28125 : reinterpret(Float64, UInt64(high - 0x00200000) << 32)
        (1.0 - qx) - ((half - qx) - correction)
    end

    q = mod(quadrant, 4)
    q == 0 && return complex(c, s)
    q == 1 && return complex(-s, c)
    q == 2 && return complex(-c, -s)
    return complex(s, -c)
end

_chebtech1_fft_rotation(k, n, ::Type{Float64}) = _chebtech1_rotation(k * pi / (2n))
_chebtech1_fft_rotation(k, n, ::Type{Float32}) = cispi(Float32(k) / Float32(2n))

_chebtech1_fft_input(x::AbstractMatrix{<:Union{Float64,ComplexF64}}) = x
_chebtech1_fft_input(x) = _fft_prep(x)

"""
    coeffs = vals2coeffs(ChebTech1, values)

Port of `chebtech1.vals2coeffs`: values at 1st-kind points -> Chebyshev
coefficients (via the FFT).  A Vector input gives a Vector.
"""
function vals2coeffs(::Type{ChebTech1}, values::AbstractMatrix)
    values = _tomat(values)
    n = size(values, 1)
    n <= 1 && return _fft_prep(values)
    values = _chebtech1_fft_input(values)
    return narrowreal(_chebtech_transform(ChebTech1, values, Val(true), _execution_threading()))
end

function _chebtech_transform(::Type{ChebTech1}, values, ::Val{true}, threading)
    n = size(values, 1)
    native = _r2r_transform(values, FFTW.REDFT10, inv(n);
                            first_output=0.5, reverse_input=true, parity=:coefficients, threading)
    native === nothing || return native
    return _chebtech1_values_fft(values, threading)
end

# Keep the precision static in the rotation comprehensions on Julia 1.11.
@noinline function _chebtech1_values_fft(values::AbstractMatrix{T}, threading,
                                        ::Type{R}=real(T)) where {T,R}
    n = size(values, 1)
    isEven = _chebtech_reflection_zero(-, values)
    isOdd = _chebtech_reflection_zero(+, values)
    w = [2 * _chebtech1_fft_rotation(k, n, R) for k in 0:n-1]
    fft_values = narrowreal(values)
    tmp = [fft_values[n:-1:1, :]; fft_values]
    coeffs = _chebtech_fftcols(tmp; inverse=true, matlab_batch=true, threading)
    coeffs = w .* coeffs[1:n, :]
    coeffs[1, :] = coeffs[1, :] ./ 2
    if eltype(fft_values) <: Real
        coeffs = real.(coeffs)
    elseif isreal(im .* values)
        coeffs = im .* imag.(coeffs)
    end
    coeffs[2:2:end, isEven] .= 0
    coeffs[1:2:end, isOdd] .= 0
    return coeffs isa Matrix{T} ? coeffs : Matrix{T}(coeffs)
end
vals2coeffs(T::Type{ChebTech1}, values::AbstractVector) = vec(vals2coeffs(T, _tomat(values)))
vals2coeffs(T::Type{ChebTech1}, values::Number) = values

"""
    values = coeffs2vals(ChebTech1, coeffs)

Port of `chebtech1.coeffs2vals`: Chebyshev coefficients -> values at
1st-kind points.  A Vector input gives a Vector.
"""
function coeffs2vals(::Type{ChebTech1}, coeffs::AbstractMatrix)
    coeffs = _tomat(coeffs)
    n, m = size(coeffs)
    n <= 1 && return narrowreal(_fft_prep(coeffs))
    coeffs = _chebtech1_fft_input(coeffs)
    return narrowreal(_chebtech_transform(ChebTech1, coeffs, Val(false), _execution_threading()))
end

function _chebtech_transform(::Type{ChebTech1}, coeffs, ::Val{false}, threading)
    native = _r2r_transform(coeffs, FFTW.REDFT01, 0.5;
                            first_input=2, reverse_output=true, parity=:values, threading)
    native === nothing || return native
    return _chebtech1_coeffs_fft(coeffs, threading)
end

@noinline function _chebtech1_coeffs_fft(coeffs::AbstractMatrix{T}, threading,
                                        ::Type{R}=real(T)) where {T,R}
    if T <: Complex && isreal(coeffs)
        return Matrix{T}(_chebtech1_coeffs_fft(real.(coeffs), threading, R))
    end
    n, m = size(coeffs)
    isEven = @views map(_chebtech_zero_max, eachcol(coeffs[2:2:end, :]))
    isOdd = @views map(_chebtech_zero_max, eachcol(coeffs[1:2:end, :]))
    # The zero phase is positive in MATLAB's negative rotation vector.
    w = [_chebtech1_fft_rotation(k, n, R) / 2 for k in 0:-1:(1-2n)]
    w[1] = 2 * w[1]
    w[n+1] = 0
    w[n+2:end] = -w[n+2:end]
    c_mirror = [coeffs; ones(eltype(coeffs), 1, m); coeffs[end:-1:2, :]]
    c_weight = c_mirror .* w
    transformed = _chebtech_fftcols(c_weight; matlab_batch=true, threading)
    values = if T <: Real
        _chebtech_project_values(real.(transformed), n, isEven, isOdd)
    elseif isreal(im .* coeffs)
        _chebtech_project_values(im .* imag.(transformed), n, isEven, isOdd)
    else
        _chebtech_project_values(transformed, n, isEven, isOdd)
    end
    return values isa Matrix{T} ? values : Matrix{T}(values)
end
coeffs2vals(T::Type{ChebTech1}, coeffs::AbstractVector) = vec(coeffs2vals(T, _tomat(coeffs)))
coeffs2vals(T::Type{ChebTech1}, coeffs::Number) = coeffs

"""
    alias(ChebTech1, coeffs, m)

Port of `chebtech1.alias`: alias the Chebyshev coefficients `coeffs` to
length `m` (as if sampled on `m` 1st-kind points), or pad with zeros.
"""
function alias(::Type{ChebTech1}, coeffs::AbstractMatrix, m::Integer)
    n = size(coeffs, 1)
    if m > n
        return [coeffs; zeros(eltype(coeffs), m - n, size(coeffs, 2))]
    end
    coeffs = copy(floatmat(coeffs))
    if m == 1
        e = ones(1, cld(n, 2))
        e[2:2:end] .= -1
        return e * coeffs[1:2:end, :]
    elseif m > n / 2
        j = collect((m+1):n)
        k = abs.(mod.(j .+ m .- 2, 2m) .- m .+ 1) .+ 1
        p = floor.((j .- 1 .+ m) ./ (2m))
        t = (-1) .^ p
        coeffs[k, :] = coeffs[k, :] .+ t .* coeffs[j, :]
    else
        for j in (m+1):n
            k = abs(mod(j + m - 2, 2m) - m + 1) + 1
            sgn = 1 - 2 * mod(floor(Int, (j - 1 + m) / (2m)), 2)
            coeffs[k, :] = coeffs[k, :] .+ sgn .* coeffs[j, :]
        end
    end
    return coeffs[1:m, :]
end
alias(T::Type{ChebTech1}, coeffs::AbstractVector, m::Integer) = vec(alias(T, reshape(coeffs, :, 1), m))

"""Port of `chebtech1.bary`: barycentric evaluation of values at 1st-kind points."""
function bary(::Type{ChebTech1}, x, fvals)
    n = size(fvals, 1)
    return bary(x, fvals, chebpts(ChebTech1, n), barywts(ChebTech1, n))
end
# (Disambiguation with the generic bary(x, fvals, xk, vk) signature.)
bary(T::Type{ChebTech1}, x::AbstractVecOrMat, fvals) = invoke(bary, Tuple{Type{ChebTech1},Any,Any}, T, x, fvals)
bary(T::Type{ChebTech1}, x::AbstractVecOrMat, fvals::AbstractVecOrMat) =
    invoke(bary, Tuple{Type{ChebTech1},Any,Any}, T, x, fvals)

"""
    tensorGrid(ChebTech1, N, dom)

Port of `chebtech1.tensorGrid`: tensor product grid of 1st-kind points on
the domain `dom` ([a b] / [a b c d] / [a b c d e f]).  Returns the points
(1D) or a vector of `ndgrid` arrays.
"""
tensorGrid(::Type{ChebTech1}, N, dom) = _chebtech_tensorGrid(N, dom, m -> chebpts(m[1], m[2], 1))

function _chebtech_tensorGrid(N, dom, pts)
    dim = length(N)
    if dim == 1
        return pts((N[1], dom[1:2]))
    elseif dim == 2
        xx = pts((N[1], dom[1:2]))
        yy = pts((N[2], dom[3:4]))
        return [[xx[i] for i in eachindex(xx), j in eachindex(yy)],
                [yy[j] for i in eachindex(xx), j in eachindex(yy)]]
    else
        xx = pts((N[1], dom[1:2]))
        yy = pts((N[2], dom[3:4]))
        zz = pts((N[3], dom[5:6]))
        return [[xx[i] for i in eachindex(xx), j in eachindex(yy), k in eachindex(zz)],
                [yy[j] for i in eachindex(xx), j in eachindex(yy), k in eachindex(zz)],
                [zz[k] for i in eachindex(xx), j in eachindex(yy), k in eachindex(zz)]]
    end
end
