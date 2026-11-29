# Numerical routines that MATLAB provides as built-ins and that the linalg
# group of @chebfun needs on numeric data: cubic spline interpolation
# (chebfun.spline), shape-preserving piecewise cubic Hermite interpolation
# (chebfun.pchip), piecewise linear interpolation (chebfun.interp1(...,
# 'linear')) and a point-in-polygon test (conformal).
#
# These are NOT ports of MathWorks code: they are implemented from the
# published algorithms (C. de Boor, "A Practical Guide to Splines", ch. IV
# (not-a-knot cubic spline in slope form); F. N. Fritsch & R. E. Carlson, SIAM
# J. Numer. Anal. 17 (1980) and F. N. Fritsch & J. Butland, SIAM J. Sci. Stat.
# Comput. 5 (1984) (monotone piecewise cubic slopes); the standard cubic
# Hermite form; the crossing-number point-in-polygon test) and the documented
# behaviour of MATLAB's spline/pchip/interp1/inpolygon, and checked against
# MATLAB's outputs (agreement to rounding level).
#
# Conventions: data `y` is d x n (one row per function, columns over the sites
# x, as documented for MATLAB's spline/pchip); a vector `y` is one function.
# The results are d x length(xq) matrices.

# Data sites as a sorted Float64 vector and the data as a d x n matrix sorted
# along with the sites.  `nextra` extra columns (end slopes) are allowed.
function _cubicinterp_data(x, y; allowEndSlopes::Bool = false)
    x = Float64.(vec(collect(x)))
    n = length(x)
    n >= 2 || cheb_error("CHEBFUN:interp:notEnoughPoints",
                         "At least two data points are needed.")
    Y = y isa AbstractVector ? reshape(collect(y), 1, :) : Matrix(y)
    if size(Y, 2) == 1 && size(Y, 1) > 1
        Y = reshape(Y, 1, :)          # a single column is one function
    end
    Y = Matrix{promote_type(eltype(Y), Float64)}(Y)
    slopes = nothing
    if size(Y, 2) == n + 2 && allowEndSlopes
        # The first and last values are the end slopes (clamped spline).
        slopes = Y[:, [1, n + 2]]
        Y = Y[:, 2:n+1]
    elseif size(Y, 2) != n
        cheb_error("CHEBFUN:interp:sizeMismatch",
                   "The number of data values does not match the number of sites.")
    end
    p = sortperm(x)
    x = x[p]
    Y = Y[:, p]
    all(diff(x) .> 0) || cheb_error("CHEBFUN:interp:repeatedSites",
                                    "The data sites must be distinct.")
    return x, Y, slopes
end

# Evaluate the piecewise cubic Hermite interpolant with values Y (d x n) and
# slopes S (d x n) at the sites x, at the points xq.  On [x_k, x_k+1], with
# h = x_k+1 - x_k, t = xq - x_k and delta = (y_k+1 - y_k)/h,
#     p(t) = y_k + s_k t + c2 t^2 + c3 t^3,
#     c2 = (3 delta - 2 s_k - s_k+1)/h,  c3 = (s_k - 2 delta + s_k+1)/h^2.
# Points outside [x_1, x_n] use the first / last piece (extrapolation).
function _cubichermite_eval(x, Y, S, xq)
    n = length(x)
    d = size(Y, 1)
    T = promote_type(eltype(Y), eltype(S), Float64)
    xqv = vec(collect(xq))
    out = zeros(T, d, length(xqv))
    for i in eachindex(xqv)
        xi = xqv[i]
        if isnan(xi)
            out[:, i] .= NaN
            continue
        end
        k = clamp(searchsortedlast(x, xi), 1, n - 1)
        h = x[k+1] - x[k]
        t = xi - x[k]
        for r in 1:d
            delta = (Y[r, k+1] - Y[r, k]) / h
            c2 = (3 * delta - 2 * S[r, k] - S[r, k+1]) / h
            c3 = (S[r, k] - 2 * delta + S[r, k+1]) / h^2
            out[r, i] = Y[r, k] + t * (S[r, k] + t * (c2 + t * c3))
        end
    end
    return out
end

# Slopes of the cubic spline interpolant (not-a-knot end conditions, or the
# given end slopes) for one row of data.  The slopes satisfy, at the interior
# sites (de Boor, ch. IV),
#     h_i s_{i-1} + 2 (h_{i-1} + h_i) s_i + h_{i-1} s_{i+1}
#         = 3 (h_i delta_{i-1} + h_{i-1} delta_i),
# and the not-a-knot conditions (continuity of the third derivative at x_2 and
# x_{n-1}), after elimination of s_3 resp. s_{n-2}:
#     h_2 s_1 + (h_1 + h_2) s_2
#         = ((h_1 + 2 (h_1 + h_2)) h_2 delta_1 + h_1^2 delta_2) / (h_1 + h_2),
# and symmetrically at the right end.
function _spline_slopes(h, delta, endslopes)
    n = length(h) + 1
    T = promote_type(eltype(delta), Float64)
    if n == 2
        if endslopes === nothing
            return T[delta[1], delta[1]]            # a straight line
        end
        return T[endslopes[1], endslopes[2]]
    end
    if n == 3 && endslopes === nothing
        # The not-a-knot spline is the interpolating parabola.
        c = (delta[2] - delta[1]) / (h[1] + h[2])
        return T[delta[1] - c * h[1], delta[1] + c * h[1], delta[1] + c * (h[1] + 2 * h[2])]
    end
    dl = zeros(Float64, n - 1)       # sub-diagonal:   A[i+1, i]
    dd = zeros(Float64, n)           # diagonal
    du = zeros(Float64, n - 1)       # super-diagonal: A[i, i+1]
    rhs = zeros(T, n)
    for i in 2:n-1
        dl[i-1] = h[i]
        dd[i] = 2 * (h[i-1] + h[i])
        du[i] = h[i-1]
        rhs[i] = 3 * (h[i] * delta[i-1] + h[i-1] * delta[i])
    end
    if endslopes === nothing
        s1 = h[1] + h[2]
        dd[1] = h[2]
        du[1] = s1
        rhs[1] = ((h[1] + 2 * s1) * h[2] * delta[1] + h[1]^2 * delta[2]) / s1
        sn = h[n-1] + h[n-2]
        dl[n-1] = sn
        dd[n] = h[n-2]
        rhs[n] = (h[n-1]^2 * delta[n-2] + (2 * sn + h[n-1]) * h[n-2] * delta[n-1]) / sn
    else
        dd[1] = 1
        rhs[1] = endslopes[1]
        dd[n] = 1
        rhs[n] = endslopes[2]
    end
    return Tridiagonal(dl, dd, du) \ rhs
end

"""
    _mspline(x, y, xq) -> d x length(xq) Matrix

Cubic spline interpolation with the semantics of MATLAB's `spline(x, y, xq)`:
not-a-knot end conditions, or, if `y` has two more columns than `x` has
entries, clamped end conditions with the first and last columns of `y` as
end slopes.  `y` is d x n (or a vector).
"""
function _mspline(x, y, xq)
    x, Y, endslopes = _cubicinterp_data(x, y; allowEndSlopes = true)
    h = diff(x)
    d = size(Y, 1)
    S = zeros(promote_type(eltype(Y), Float64), size(Y))
    for r in 1:d
        delta = (Y[r, 2:end] .- Y[r, 1:end-1]) ./ h
        S[r, :] = _spline_slopes(h, delta, endslopes === nothing ? nothing : endslopes[r, :])
    end
    return _cubichermite_eval(x, Y, S, xq)
end

# Shape-preserving slopes (Fritsch-Carlson / Fritsch-Butland) for one row of
# real data: at an interior site where the adjacent secant slopes have the same
# strict sign the slope is their weighted harmonic mean with weights
# w1 = 2h_k + h_{k-1}, w2 = h_k + 2h_{k-1}; otherwise it is zero.  At the end
# points a one-sided three-point estimate is used, set to zero if its sign
# differs from that of the adjacent secant, and limited to three times the
# secant if the first two secants differ in sign.
function _pchip_slopes(h, delta)
    n = length(h) + 1
    if n == 2
        return [delta[1], delta[1]]
    end
    d = zeros(n)
    for k in 2:n-1
        if sign(delta[k-1]) * sign(delta[k]) > 0
            w1 = 2 * h[k] + h[k-1]
            w2 = h[k] + 2 * h[k-1]
            d[k] = (w1 + w2) / (w1 / delta[k-1] + w2 / delta[k])
        end
    end
    d[1] = _pchip_endslope(h[1], h[2], delta[1], delta[2])
    d[n] = _pchip_endslope(h[n-1], h[n-2], delta[n-1], delta[n-2])
    return d
end

function _pchip_endslope(h1, h2, del1, del2)
    s = ((2 * h1 + h2) * del1 - h1 * del2) / (h1 + h2)
    if sign(s) != sign(del1)
        s = 0.0
    elseif (sign(del1) != sign(del2)) && (abs(s) > abs(3 * del1))
        s = 3 * del1
    end
    return s
end

"""
    _mpchip(x, y, xq) -> d x length(xq) Matrix

Shape-preserving piecewise cubic Hermite interpolation with the semantics of
MATLAB's `pchip(x, y, xq)`.  `y` is d x n (or a vector); complex data are
treated by real and imaginary parts.
"""
function _mpchip(x, y, xq)
    x, Y, _ = _cubicinterp_data(x, y)
    h = diff(x)
    d = size(Y, 1)
    S = zeros(promote_type(eltype(Y), Float64), size(Y))
    for r in 1:d
        delta = (Y[r, 2:end] .- Y[r, 1:end-1]) ./ h
        if isreal(delta)
            S[r, :] = _pchip_slopes(h, real.(delta))
        else
            S[r, :] = complex.(_pchip_slopes(h, real.(delta)), _pchip_slopes(h, imag.(delta)))
        end
    end
    return _cubichermite_eval(x, Y, S, xq)
end

"""
    _minterp1linear(x, y, xq) -> length(xq) x d Matrix

Piecewise linear interpolation with the semantics of MATLAB's
`interp1(x, y, xq, 'linear')` for n x d data `y` (NaN outside
`[x(1), x(end)]`).
"""
function _minterp1linear(x, y, xq)
    x = Float64.(vec(collect(x)))
    Y = y isa AbstractVector ? reshape(collect(y), :, 1) : Matrix(y)
    if size(Y, 1) == 1 && length(x) > 1
        Y = reshape(Y, :, 1)
    end
    if !issorted(x)
        p = sortperm(x)
        x = x[p]
        Y = Y[p, :]
    end
    n = length(x)
    d = size(Y, 2)
    T = promote_type(eltype(Y), Float64)
    xqv = vec(collect(xq))
    v = fill(T(NaN), length(xqv), d)
    for i in eachindex(xqv)
        xi = xqv[i]
        (isnan(xi) || xi < x[1] || xi > x[n]) && continue
        j = searchsortedlast(x, xi)
        if j >= n
            v[i, :] = Y[n, :]
        elseif xi == x[j]
            v[i, :] = Y[j, :]
        else
            t = (xi - x[j]) / (x[j+1] - x[j])
            v[i, :] = Y[j, :] .+ t .* (Y[j+1, :] .- Y[j, :])
        end
    end
    return v
end

"""
    _minpolygon(xq, yq, xv, yv) -> BitArray

Points inside or on the edge of the polygon with vertices (xv, yv), as
MATLAB's `inpolygon(xq, yq, xv, yv)` (crossing-number test; points on an
edge count as inside).
"""
function _minpolygon(xq, yq, xv, yv)
    xv = vec(collect(xv))
    yv = vec(collect(yv))
    if !(xv[1] == xv[end] && yv[1] == yv[end])
        xv = [xv; xv[1]]
        yv = [yv; yv[1]]
    end
    nv = length(xv)
    out = falses(size(xq))
    for i in eachindex(xq)
        px = xq[i]
        py = yq[i]
        inside = false
        onedge = false
        for k in 1:nv-1
            x1, y1, x2, y2 = xv[k], yv[k], xv[k+1], yv[k+1]
            # On the edge?
            cr = (x2 - x1) * (py - y1) - (y2 - y1) * (px - x1)
            if abs(cr) <= 1e-14 * max(1.0, abs(x2 - x1) + abs(y2 - y1)) &&
               min(x1, x2) <= px <= max(x1, x2) && min(y1, y2) <= py <= max(y1, y2)
                onedge = true
                break
            end
            if (y1 > py) != (y2 > py)
                xint = x1 + (py - y1) * (x2 - x1) / (y2 - y1)
                if px < xint
                    inside = !inside
                end
            end
        end
        out[i] = inside || onedge
    end
    return out
end
