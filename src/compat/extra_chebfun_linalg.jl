# MATLAB built-in numerical routines needed by the linalg group of @chebfun
# (chebfun.spline, chebfun.pchip, chebfun.interp1(..., 'linear'),
# conformal): ports of MATLAB's polyfun spline.m, pchip.m (with chckxy, pwch,
# mkpp, ppval) and the 'linear' method of interp1, plus inpolygon.
#
# Conventions follow MATLAB: the data `y` is d x n (one row per function, the
# LAST dimension runs over the sites x), the query points `xq` a vector.

# MATLAB chckxy (for real, vector x without NaNs): sort the sites, reshape y
# to d x n and extract end slopes (if y has n+2 columns).
function _mchckxy(x, y; endslopesAllowed::Bool = false)
    x = Float64.(vec(collect(x)))
    n = length(x)
    n < 2 && cheb_error("MATLAB:chckxy:NotEnoughPts", "There should be at least two data points.")
    if any(isnan, x)
        cheb_error("MATLAB:chckxy:NaN", "NaN data sites are not supported.")
    end
    if issorted(x) && all(diff(x) .> 0)
        ind = collect(1:n)
    else
        ind = sortperm(x)
        x = x[ind]
        all(diff(x) .> 0) || cheb_error("MATLAB:chckxy:RepeatedSites",
                                        "The data sites should be distinct.")
    end
    if y isa AbstractVector
        Y = reshape(collect(y), 1, :)     # a vector is 1 x n (sizey = 1)
    else
        Y = Matrix(y)
        if size(Y, 2) == 1                # n x 1 is also treated as 1 x n
            Y = reshape(Y, 1, :)
        end
    end
    T = promote_type(eltype(Y), Float64)
    Y = Matrix{T}(Y)
    yn = size(Y, 2)
    endslopes = nothing
    if yn == n
        endslopes = nothing
    elseif endslopesAllowed && yn == n + 2
        endslopes = Y[:, [1, n + 2]]
        Y = Y[:, 2:n+1]
        all(isfinite, endslopes) || cheb_error("MATLAB:chckxy:EndslopeNaN",
                                               "The endslopes must be finite.")
    else
        cheb_error("MATLAB:chckxy:NumSitesMismatchValues",
                   "The number of sites, $n, is incompatible with the number of values, $yn.")
    end
    Y = Y[:, ind]
    return x, Y, endslopes
end

# MATLAB pwch: piecewise cubic Hermite coefficients (d*(n-1)) x 4 (rows ordered
# as MATLAB's reshape: piece-major, function-minor).
function _mpwch(x, y, s, dx, divdif)
    d = size(y, 1)
    n = length(x)
    dxd = repeat(reshape(dx, 1, :), d, 1)
    dzzdx = (divdif .- s[:, 1:n-1]) ./ dxd
    dzdxdx = (s[:, 2:n] .- divdif) ./ dxd
    dnm1 = d * (n - 1)
    coefs = hcat(reshape((dzdxdx .- dzzdx) ./ dxd, dnm1, 1),
                 reshape(2 .* dzzdx .- dzdxdx, dnm1, 1),
                 reshape(s[:, 1:n-1], dnm1, 1),
                 reshape(y[:, 1:n-1], dnm1, 1))
    return coefs
end

# MATLAB ppval for a pp with breaks `b` (length l+1), coefficients (d*l) x k,
# at the points xq.  Returns a d x length(xq) matrix.
function _mppval(b::AbstractVector, coefs::AbstractMatrix, d::Int, xq::AbstractVector)
    l = length(b) - 1
    k = size(coefs, 2)
    lx = length(xq)
    xs = Float64.(collect(xq))
    # [~, index] = histc(xs, [-inf, b(2:l), inf]):
    edges = [-Inf; b[2:l]; Inf]
    index = zeros(Int, lx)
    for i in 1:lx
        xi = xs[i]
        if isnan(xi)
            index[i] = 0
        elseif xi == Inf
            index[i] = l
        else
            index[i] = searchsortedlast(edges, xi)
            index[i] = min(index[i], l)
        end
    end
    nogood = findall(==(0), index)
    xs[nogood] .= NaN
    index[nogood] .= 1
    xs = xs .- b[index]
    T = promote_type(eltype(coefs), Float64)
    v = zeros(T, d, lx)
    for i in 1:lx, r in 1:d
        row = d * (index[i] - 1) + r
        val = coefs[row, 1]
        for j in 2:k
            val = xs[i] * val + coefs[row, j]
        end
        v[r, i] = val
    end
    return v
end

"""
    _mspline(x, y, xq) -> d x length(xq) Matrix

MATLAB `spline(x, y, xq)` (not-a-knot cubic spline; if `y` has two more
columns than `x` has entries, the first and last are the end slopes).  `y` is
d x n (or a vector).
"""
function _mspline(x, y, xq)
    x, y, endslopes = _mchckxy(x, y; endslopesAllowed = true)
    n = length(x)
    yd = size(y, 1)
    dx = diff(x)
    divdif = diff(y, dims = 2) ./ reshape(dx, 1, :)
    if n == 2
        if endslopes === nothing
            # the interpolant is a straight line
            coefs = hcat(reshape(divdif, :, 1), y[:, 1])
            return _mppval(x, coefs, yd, xq)
        else
            coefs = _mpwch(x, y, endslopes, dx, divdif)
            return _mppval(x, coefs, yd, xq)
        end
    elseif n == 3 && endslopes === nothing
        # the interpolant is a parabola
        y = copy(y)
        y[:, 2:3] = divdif
        y[:, 3] = vec(diff(divdif, dims = 2) ./ (x[3] - x[1]))
        y[:, 2] = y[:, 2] .- y[:, 3] .* dx[1]
        coefs = y[:, [3, 2, 1]]
        return _mppval(x[[1, 3]], coefs, yd, xq)
    else
        T = promote_type(eltype(y), Float64)
        b = zeros(T, yd, n)
        b[:, 2:n-1] = 3 .* (reshape(dx[2:n-1], 1, :) .* divdif[:, 1:n-2] .+
                            reshape(dx[1:n-2], 1, :) .* divdif[:, 2:n-1])
        if endslopes === nothing
            x31 = x[3] - x[1]
            xn = x[n] - x[n-2]
            b[:, 1] = ((dx[1] + 2 * x31) * dx[2] .* divdif[:, 1] .+ dx[1]^2 .* divdif[:, 2]) ./ x31
            b[:, n] = (dx[n-1]^2 .* divdif[:, n-2] .+ (2 * xn + dx[n-1]) * dx[n-2] .* divdif[:, n-1]) ./ xn
        else
            x31 = 0.0
            xn = 0.0
            b[:, [1, n]] = reshape(dx[[2, n - 2]], 1, :) .* endslopes
        end
        # c = spdiags([[x31;dx(1:n-2);0] [dx(2);2*(dx(2:n-1)+dx(1:n-2));dx(n-2)]
        #              [0;dx(2:n-1);xn]], [-1 0 1], n, n);
        sub = [x31; dx[1:n-2]]                       # c(i+1, i)
        dia = [dx[2]; 2 .* (dx[2:n-1] .+ dx[1:n-2]); dx[n-2]]
        sup = [dx[2:n-1]; xn]                        # c(i, i+1)
        c = Tridiagonal(sub, dia, sup)
        # s = b/c  <=>  s = (c.' \ b.').'
        s = transpose(transpose(c) \ Matrix(transpose(b)))
        coefs = _mpwch(x, y, Matrix(s), dx, divdif)
        return _mppval(x, coefs, yd, xq)
    end
end

# MATLAB pchipSlopes (derivative values for shape-preserving interpolation).
function _mpchipSlopes(h, del)
    n = length(h) + 1
    if n == 2
        return fill(del[1], n)
    end
    T = promote_type(eltype(del), Float64)
    d = zeros(T, n)
    k = findall(sign.(del[1:n-2]) .* sign.(del[2:n-1]) .> 0)
    w1 = 2 .* h[k .+ 1] .+ h[k]
    w2 = h[k .+ 1] .+ 2 .* h[k]
    d[k .+ 1] = (w1 .+ w2) ./ (w1 ./ del[k] .+ w2 ./ del[k .+ 1])
    # Slopes at endpoints
    d[1] = ((2 * h[1] + h[2]) * del[1] - h[1] * del[2]) / (h[1] + h[2])
    if sign(d[1]) != sign(del[1])
        d[1] = 0
    elseif (sign(del[1]) != sign(del[2])) && (abs(d[1]) > abs(3 * del[1]))
        d[1] = 3 * del[1]
    end
    d[n] = ((2 * h[n-1] + h[n-2]) * del[n-1] - h[n-1] * del[n-2]) / (h[n-1] + h[n-2])
    if sign(d[n]) != sign(del[n-1])
        d[n] = 0
    elseif (sign(del[n-1]) != sign(del[n-2])) && (abs(d[n]) > abs(3 * del[n-1]))
        d[n] = 3 * del[n-1]
    end
    return d
end

"""
    _mpchip(x, y, xq) -> d x length(xq) Matrix

MATLAB `pchip(x, y, xq)` (shape-preserving piecewise cubic Hermite
interpolation).  `y` is d x n (or a vector).
"""
function _mpchip(x, y, xq)
    x, y, _ = _mchckxy(x, y)
    h = diff(x)
    m = size(y, 1)
    delta = diff(y, dims = 2) ./ reshape(h, 1, :)
    T = promote_type(eltype(y), Float64)
    slopes = zeros(T, size(y))
    for r in 1:m
        if isreal(delta)
            slopes[r, :] = _mpchipSlopes(h, real.(delta[r, :]))
        else
            realSlopes = _mpchipSlopes(h, real.(delta[r, :]))
            imagSlopes = _mpchipSlopes(h, imag.(delta[r, :]))
            slopes[r, :] = complex.(realSlopes, imagSlopes)
        end
    end
    coefs = _mpwch(x, y, slopes, h, delta)
    return _mppval(x, coefs, m, xq)
end

"""
    _minterp1linear(x, y, xq) -> length(xq) x d Matrix

MATLAB `interp1(x, y, xq, 'linear')` for a sorted vector `x` and n x d data
`y` (NaN outside `[x(1), x(end)]`).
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

MATLAB `inpolygon(xq, yq, xv, yv)`: points inside or on the edge of the
polygon with vertices (xv, yv).  (Crossing-number test; points on an edge
count as inside.)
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
