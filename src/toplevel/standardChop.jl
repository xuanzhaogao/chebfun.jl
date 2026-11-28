"""
    standardChop(coeffs, tol=eps)

Port of standardChop.m (Aurentz & Trefethen, "Chopping a Chebyshev series").
Returns the cutoff index (1-based): the number of coefficients to keep.
"""
function standardChop(coeffs::AbstractVector, tol::Real = chebfunpref().chebfuneps)
    if tol >= 1
        return 1
    end
    n = length(coeffs)
    cutoff = n
    if n < 17
        return cutoff
    end
    b = abs.(coeffs)
    m = fill(float(b[end]), n)
    for j in n-1:-1:1
        m[j] = max(b[j], m[j+1])
    end
    if m[1] == 0
        return 1
    end
    envelope = m ./ m[1]

    plateauPoint = 0
    j2 = 0
    for j in 2:n
        j2 = Int(mround(1.25 * j + 5))
        if j2 > n
            return cutoff
        end
        e1 = envelope[j]
        e2 = envelope[j2]
        r = 3 * (1 - log(e1) / log(tol))
        plateau = (e1 == 0) | (e2 / e1 > r)
        if plateau
            plateauPoint = j - 1
            break
        end
    end

    if envelope[plateauPoint] == 0
        cutoff = plateauPoint
    else
        j3 = count(>=(tol^(7 / 6)), envelope)
        if j3 < j2
            j2 = j3 + 1
            envelope[j2] = tol^(7 / 6)
        end
        cc = log10.(envelope[1:j2])
        cc = cc .+ linspace(0, (-1 / 3) * log10(tol), j2)
        d = argmin(cc)
        cutoff = max(d - 1, 1)
    end
    return cutoff
end
standardChop(coeffs::AbstractMatrix, args...) = standardChop(vec(coeffs), args...)
