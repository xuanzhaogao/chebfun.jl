# Static methods of @chebtech2 (2nd-kind Chebyshev points).

"""
    chebpts(ChebTech2, n) -> x            (2nd-kind points, ascending, length n)
    chebtech2_chebpts(n) -> (x, w, v, t)  (points, quad weights, bary weights, angles)
"""
function chebpts(::Type{ChebTech2}, n::Integer)
    n == 0 && return Float64[]
    n == 1 && return [0.0]
    m = n - 1
    return [sin(pi * k / (2 * m)) for k in (-m):2:m]
end
function chebtech2_chebpts(n::Integer)
    x = chebpts(ChebTech2, n)
    return x, quadwts(ChebTech2, n), barywts(ChebTech2, n), angles(ChebTech2, n)
end

"""Barycentric weights for 2nd-kind points (port of chebtech2.barywts)."""
function barywts(::Type{ChebTech2}, n::Integer)
    n == 0 && return Float64[]
    n == 1 && return [1.0]
    v = [ones(n - 1); 0.5]
    v[end-1:-2:1] .= -1
    v[1] = 0.5 * v[1]
    return v
end

"""Clenshaw-Curtis quadrature weights (port of chebtech2.quadwts); row-like Vector."""
function quadwts(::Type{ChebTech2}, n::Integer)
    n == 0 && return Float64[]
    n == 1 && return [2.0]
    c = 2.0 ./ [1.0; 1.0 .- (2:2:(n-1)) .^ 2]
    c = [c; c[div(n, 2):-1:2]]
    w = real(ifft(c))
    w = [w; 0.0]
    w[1] = w[1] / 2
    w[n] = w[1]
    return w
end

"""Angles of the 2nd-kind points (port of chebtech2.angles)."""
function angles(::Type{ChebTech2}, n::Integer)
    n == 0 && return Float64[]
    n == 1 && return [pi / 2]
    m = n - 1
    return collect((m:-1:0)) .* (pi / m)
end

"""Port of @chebtech2/vals2coeffs.m."""
function vals2coeffs(::Type{ChebTech2}, values::AbstractMatrix)
    n = size(values, 1)
    n <= 1 && return floatmat(values)
    isEven = vec(maximum(abs.(values .- reverse(values; dims = 1)); dims = 1) .== 0)
    isOdd = vec(maximum(abs.(values .+ reverse(values; dims = 1)); dims = 1) .== 0)
    tmp = [values[n:-1:2, :]; values[1:n-1, :]]
    if isreal(values)
        coeffs = real(ifft(complex(float(tmp)), 1))
    elseif isreal(im .* values)
        coeffs = im .* real(ifft(complex(float(imag(tmp))), 1))
    else
        coeffs = ifft(complex(float(tmp)), 1)
    end
    coeffs = coeffs[1:n, :]
    coeffs[2:n-1, :] .*= 2
    coeffs[2:2:end, isEven] .= 0
    coeffs[1:2:end, isOdd] .= 0
    return floatmat(coeffs)
end
vals2coeffs(T::Type{ChebTech2}, values::AbstractVector) = vals2coeffs(T, reshape(values, :, 1))

"""Port of @chebtech2/coeffs2vals.m."""
function coeffs2vals(::Type{ChebTech2}, coeffs::AbstractMatrix)
    n = size(coeffs, 1)
    n <= 1 && return floatmat(coeffs)
    isEven = vec(maximum(abs.(coeffs[2:2:end, :]); dims = 1) .== 0)
    isOdd = vec(maximum(abs.(coeffs[1:2:end, :]); dims = 1) .== 0)
    coeffs = copy(coeffs)
    coeffs[2:n-1, :] ./= 2
    tmp = [coeffs; coeffs[n-1:-1:2, :]]
    if isreal(coeffs)
        values = real(fft(complex(float(tmp)), 1))
    elseif isreal(im .* coeffs)
        values = im .* real(fft(complex(float(imag(tmp))), 1))
    else
        values = fft(complex(float(tmp)), 1)
    end
    values = values[n:-1:1, :]
    values[:, isEven] = (values[:, isEven] .+ reverse(values[:, isEven]; dims = 1)) ./ 2
    values[:, isOdd] = (values[:, isOdd] .- reverse(values[:, isOdd]; dims = 1)) ./ 2
    return floatmat(values)
end
coeffs2vals(T::Type{ChebTech2}, coeffs::AbstractVector) = coeffs2vals(T, reshape(coeffs, :, 1))

"""
    refine(ChebTech2, op, values, pref) -> (values, giveUp)

Port of @chebtech2/refine.m ('nested' and 'resampling' strategies).
"""
function refine(::Type{ChebTech2}, op, values, pref)
    refFunc = pref.refinementFunction
    if refFunc isa AbstractString && lowercase(refFunc) == "nested"
        values, giveUp = _chebtech2_refineNested(op, values, pref)
    elseif refFunc isa AbstractString && lowercase(refFunc) == "resampling"
        values, giveUp = _chebtech2_refineResampling(op, values, pref)
    else
        values, giveUp = refFunc(op, values, pref)
    end
    return values, giveUp
end

function _chebtech2_refineResampling(op, values, pref)
    if isempty(values)
        n = 2^ceil(Int, log2(pref.minSamples - 1)) + 1
    else
        pow = log2(size(values, 1) - 1)
        if pow == floor(pow) && pow > 5
            n = Int(mround(2^(floor(pow) + 0.5))) + 1
            n = n - mod(n, 2) + 1
        else
            n = 2^(Int(floor(pow)) + 1) + 1
        end
    end
    if n > pref.maxLength
        if isempty(values)
            n = Int(pref.maxLength)
            giveUp = false
        else
            return values, true
        end
    else
        giveUp = false
    end
    x = chebpts(ChebTech2, n)
    if pref.extrapolate
        valuesTemp = evalop(op, x[2:n-1])
        nans = fill(NaN, 1, size(valuesTemp, 2))
        values = [nans; valuesTemp; nans]
    else
        values = evalop(op, x)
    end
    return values, giveUp
end

function _chebtech2_refineNested(op, values, pref)
    if isempty(values)
        return _chebtech2_refineResampling(op, values, pref)
    end
    n = 2 * size(values, 1) - 1
    if n > pref.maxLength
        return values, true
    end
    x = chebpts(ChebTech2, n)
    x = x[2:2:end-1]
    newvals = evalop(op, x)
    T = promote_type(eltype(values), eltype(newvals))
    out = Matrix{T}(undef, n, size(values, 2))
    out[1:2:n, :] = values
    out[2:2:end-1, :] = newvals
    return out, false
end

"""Port of @chebtech2/alias.m."""
function alias(::Type{ChebTech2}, coeffs::AbstractMatrix, m::Integer)
    n = size(coeffs, 1)
    if m > n
        return [coeffs; zeros(eltype(coeffs), m - n, size(coeffs, 2))]
    end
    coeffs = copy(coeffs)
    if m == 1
        e = ones(1, cld(n, 2))
        e[2:2:end] .= -1
        return e * coeffs[1:2:end, :]
    elseif m > n / 2
        j = (m+1):n
        k = abs.(mod.(j .+ m .- 3, 2m - 2) .- m .+ 2) .+ 1
        coeffs[k, :] = coeffs[k, :] .+ coeffs[j, :]
    else
        for j in (m+1):n
            k = abs(mod(j + m - 3, 2m - 2) - m + 2) + 1
            coeffs[k, :] = coeffs[k, :] .+ coeffs[j, :]
        end
    end
    return coeffs[1:m, :]
end

"""Port of @chebtech2/bary.m: evaluate values at 2nd-kind points by barycentric formula."""
function bary(::Type{ChebTech2}, x, fvals)
    n = size(fvals, 1)
    return bary(x, fvals, chebpts(ChebTech2, n), barywts(ChebTech2, n))
end
