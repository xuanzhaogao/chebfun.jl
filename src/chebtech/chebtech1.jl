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

"""
    coeffs = vals2coeffs(ChebTech1, values)

Port of `chebtech1.vals2coeffs`: values at 1st-kind points -> Chebyshev
coefficients (via the FFT).  A Vector input gives a Vector.
"""
function vals2coeffs(::Type{ChebTech1}, values::AbstractMatrix)
    n = size(values, 1)
    n <= 1 && return floatmat(values)
    values = floatmat(values)
    isEven = vec(mmaxdim(abs.(values .- flipud(values)), 1) .== 0)
    isOdd = vec(mmaxdim(abs.(values .+ flipud(values)), 1) .== 0)
    w = 2 .* exp.(im .* (collect(0:n-1) .* pi ./ (2 * n)))
    tmp = [values[n:-1:1, :]; values]
    coeffs = _fftcols(tmp; inverse = true, matlab_batch = true)
    coeffs = w .* coeffs[1:n, :]
    coeffs[1, :] = coeffs[1, :] ./ 2
    if isreal(values)
        coeffs = real.(coeffs)
    elseif isreal(im .* values)
        coeffs = im .* imag.(coeffs)
    end
    coeffs[2:2:end, isEven] .= 0
    coeffs[1:2:end, isOdd] .= 0
    return floatmat(coeffs)
end
vals2coeffs(T::Type{ChebTech1}, values::AbstractVector) = vec(vals2coeffs(T, reshape(values, :, 1)))
vals2coeffs(T::Type{ChebTech1}, values::Number) = values

"""
    values = coeffs2vals(ChebTech1, coeffs)

Port of `chebtech1.coeffs2vals`: Chebyshev coefficients -> values at
1st-kind points.  A Vector input gives a Vector.
"""
function coeffs2vals(::Type{ChebTech1}, coeffs::AbstractMatrix)
    n, m = size(coeffs)
    n <= 1 && return floatmat(coeffs)
    coeffs = floatmat(coeffs)
    isEven = vec(mmaxdim(abs.(coeffs[2:2:end, :]), 1) .== 0)
    isOdd = vec(mmaxdim(abs.(coeffs[1:2:end, :]), 1) .== 0)
    w = exp.(im .* (-(collect(0:2n-1) .* pi ./ (2 * n)))) ./ 2
    w[1] = 2 * w[1]
    w[n+1] = 0
    w[n+2:end] = -w[n+2:end]
    c_mirror = [coeffs; ones(1, m); coeffs[end:-1:2, :]]
    c_weight = c_mirror .* w
    values = _fftcols(c_weight; matlab_batch = true)
    values = values[n:-1:1, :]
    if isreal(coeffs)
        values = real.(values)
    elseif isreal(im .* coeffs)
        values = im .* imag.(values)
    end
    values[:, isEven] = (values[:, isEven] .+ flipud(values[:, isEven])) ./ 2
    values[:, isOdd] = (values[:, isOdd] .- flipud(values[:, isOdd])) ./ 2
    return floatmat(values)
end
coeffs2vals(T::Type{ChebTech1}, coeffs::AbstractVector) = vec(coeffs2vals(T, reshape(coeffs, :, 1)))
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
function _refineResampling(::Type{ChebTech1}, op, values, pref)
    n, giveUp = _resamplingSize(values, pref)
    giveUp && return values, true
    x = chebpts(ChebTech1, n)
    return evalop(op, x), false
end

function _refineNested(::Type{ChebTech1}, op, values, pref)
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
