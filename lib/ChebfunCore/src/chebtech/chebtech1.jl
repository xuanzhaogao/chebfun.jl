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
    if n == 0
        x = Float64[]; w = Float64[]; v = Float64[]; t = Float64[]
    elseif n == 1
        x = [0.0]; w = [2.0]; v = [1.0]; t = [pi / 2]
    else
        x = [sin(pi * (k / (2 * n))) for k in (-n+1):2:(n-1)]
        nargout <= 1 && return x
        w = quadwts(ChebTech1, n)
        v = nargout > 2 ? barywts(ChebTech1, n) : Float64[]
        t = nargout > 3 ? angles(ChebTech1, n) : Float64[]
    end
    nargout <= 1 && return x
    return x, w, v, t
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
    # Infer the FFT fallback only when the native transform declines the input.
    return Base.inferencebarrier(_chebtech1_values_fft)(values, threading)::Matrix{eltype(values)}
end

function _chebtech1_values_fft(values, threading)
    n = size(values, 1)
    isEven = vec(mmaxdim(abs.(values .- flipud(values)), 1) .== 0)
    isOdd = vec(mmaxdim(abs.(values .+ flipud(values)), 1) .== 0)
    R = real(eltype(values))
    w = [2 * _chebtech1_fft_rotation(k, n, R) for k in 0:n-1]
    tmp = [values[n:-1:1, :]; values]
    coeffs = _chebtech_fftcols(tmp; inverse=true, matlab_batch=true, threading)
    coeffs = w .* coeffs[1:n, :]
    coeffs[1, :] = coeffs[1, :] ./ 2
    if eltype(values) <: Real
        coeffs = real.(coeffs)
    elseif isreal(im .* values)
        coeffs = im .* imag.(coeffs)
    end
    coeffs[2:2:end, isEven] .= 0
    coeffs[1:2:end, isOdd] .= 0
    return coeffs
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
    n <= 1 && return _fft_prep(coeffs)
    coeffs = _chebtech1_fft_input(coeffs)
    return narrowreal(_chebtech_transform(ChebTech1, coeffs, Val(false), _execution_threading()))
end

function _chebtech_transform(::Type{ChebTech1}, coeffs, ::Val{false}, threading)
    native = _r2r_transform(coeffs, FFTW.REDFT01, 0.5;
                            first_input=2, reverse_output=true, parity=:values, threading)
    native === nothing || return native
    return Base.inferencebarrier(_chebtech1_coeffs_fft)(coeffs, threading)::Matrix{eltype(coeffs)}
end

function _chebtech1_coeffs_fft(coeffs, threading)
    n, m = size(coeffs)
    isEven = vec(mmaxdim(abs.(coeffs[2:2:end, :]), 1) .== 0)
    isOdd = vec(mmaxdim(abs.(coeffs[1:2:end, :]), 1) .== 0)
    # The zero phase is positive in MATLAB's negative rotation vector.
    R = real(eltype(coeffs))
    w = [_chebtech1_fft_rotation(k, n, R) / 2 for k in 0:-1:(1-2n)]
    w[1] = 2 * w[1]
    w[n+1] = 0
    w[n+2:end] = -w[n+2:end]
    c_mirror = [coeffs; ones(eltype(coeffs), 1, m); coeffs[end:-1:2, :]]
    c_weight = c_mirror .* w
    values = _chebtech_fftcols(c_weight; matlab_batch=true, threading)
    values = values[n:-1:1, :]
    if eltype(coeffs) <: Real
        values = real.(values)
    elseif isreal(im .* coeffs)
        values = im .* imag.(values)
    end
    values[:, isEven] = (values[:, isEven] .+ flipud(values[:, isEven])) ./ 2
    values[:, isOdd] = (values[:, isOdd] .- flipud(values[:, isOdd])) ./ 2
    return values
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

# Port of the subfunctions of @chebtech1/refine.m.
Base.@nospecializeinfer function _refineResampling(::Type{ChebTech1}, @nospecialize(op), values, pref)
    n, giveUp = _resamplingSize(values, pref)
    giveUp && return values, true
    x = chebpts(ChebTech1, n)
    return evalop(op, x), false
end

Base.@nospecializeinfer function _refineNested(::Type{ChebTech1}, @nospecialize(op), values, pref)
    if isempty(values)
        # We're just starting out:
        return _refineResampling(ChebTech1, op, values, pref)
    end
    # Compute new n by tripling (1st-kind grids are nested by factors of 3):
    n = size(values, 1)
    if n < pref.maxLength && 3 * n > pref.maxLength
        # Sample at maxLength points (no nesting possible).
        n = Int(pref.maxLength)
        x = chebpts(ChebTech1, n)
        return evalop(op, x), false
    elseif n < pref.maxLength
        n = 3 * n
        x = chebpts(ChebTech1, n)
        x1 = x[1:3:end-2]
        x3 = x[3:3:end]
        v1 = evalop(op, x1)
        v3 = evalop(op, x3)
        T = promote_type(eltype(values), eltype(v1), eltype(v3))
        newValues = Matrix{T}(undef, n, size(v1, 2))
        newValues[1:3:n, :] = v1
        newValues[3:3:n, :] = v3
        newValues[2:3:n, :] = values
        return newValues, false
    else
        return values, true
    end
end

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
