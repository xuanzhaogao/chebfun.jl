# Clean-room implementation of the contour matrix of MATLAB's built-in
# `C = contourc(x, y, Z, v)` (used by @separableApprox/roots.m and
# @chebfun2v/roots.m).  MATLAB's contourc is proprietary; this is an
# independent marching-squares implementation of its documented behaviour:
#
#   * Z is an m x n matrix of values at the grid points (x[j], y[i]);
#   * the result is a 2 x N matrix; each contour line is stored as a header
#     column [level; npoints] followed by its npoints points [x; y];
#   * the contour lines are polylines through the cell edges, the crossing
#     points are found by linear interpolation along the edges, and closed
#     lines repeat their first point at the end;
#   * `v` a vector of levels; `[v, v]` (two equal entries) means the single
#     level v; a scalar integer `n` means n automatically chosen levels.
#
# The order of the lines and their orientation may differ from MATLAB's, but
# the format and the geometry are the same.

"""
    C = _chebfun2_contourc(x, y, Z, levels)
    C = _chebfun2_contourc(Z, levels)

Contour matrix of the matrix `Z` (values at the points `(x[j], y[i])`) for
the given contour levels, in the format of MATLAB's `contourc` (a 2 x N
`Matrix{Float64}`: for each contour line, a column `[level; npoints]`
followed by the `npoints` points `[x; y]` of the line).  Lines are traced by
marching squares with linear interpolation on the cell edges; closed lines
repeat their first point.  Saddle cells are resolved with the average of the
four corner values.  `levels` is a vector of levels (`[v, v]` means the
single level `v`) or a scalar number of levels.
"""
function _chebfun2_contourc(x::AbstractVecOrMat, y::AbstractVecOrMat, Z::AbstractMatrix, levels)
    m, n = size(Z)
    xv = _c2v_gridvec(x, n, 2)
    yv = _c2v_gridvec(y, m, 1)
    lev = _c2v_contourlevels(Z, levels)
    C = Matrix{Float64}(undef, 2, 0)
    cols = Vector{Vector{Float64}}()
    for v in lev
        for line in _c2v_contourlines(xv, yv, Z, v)
            push!(cols, [v, size(line, 2)])
            for k in 1:size(line, 2)
                push!(cols, line[:, k])
            end
        end
    end
    isempty(cols) && return C
    return reduce(hcat, cols)
end
_chebfun2_contourc(Z::AbstractMatrix, levels) =
    _chebfun2_contourc(collect(1.0:size(Z, 2)), collect(1.0:size(Z, 1)), Z, levels)

# Grid vector from a vector or a meshgrid matrix (dim 2: x varies along rows).
function _c2v_gridvec(x, len, dim)
    if x isa AbstractMatrix && size(x, 1) > 1 && size(x, 2) > 1
        v = dim == 2 ? vec(x[1, :]) : vec(x[:, 1])
    else
        v = vec(x)
    end
    length(v) == len || cheb_error("CHEBFUN:contourc:size",
                                   "The lengths of X and Y must match the size of Z.")
    return Float64.(v)
end

# Levels: [v v] -> v; a scalar count -> automatic levels; otherwise the vector.
function _c2v_contourlevels(Z, levels)
    if levels isa Number
        nlev = Int(levels)
        zf = filter(isfinite, vec(Z))
        isempty(zf) && return Float64[]
        zmin, zmax = extrema(zf)
        zmin == zmax && return Float64[]
        return collect(range(zmin, zmax; length = nlev + 2))[2:end-1]
    end
    lv = Float64.(vec(collect(levels)))
    if length(lv) == 2 && lv[1] == lv[2]
        return lv[1:1]
    end
    return lv
end

# Contour lines of Z at the level v: a vector of 2 x k matrices of points.
function _c2v_contourlines(x::Vector{Float64}, y::Vector{Float64}, Z::AbstractMatrix, v::Float64)
    m, n = size(Z)
    lines = Matrix{Float64}[]
    (m < 2 || n < 2) && return lines
    hi(z) = z >= v
    ok(z) = !isnan(z)

    # Edge numbering.  Horizontal edge (i, j): between (i, j) and (i, j+1),
    # i = 1:m, j = 1:n-1.  Vertical edge (i, j): between (i, j) and (i+1, j),
    # i = 1:m-1, j = 1:n.
    nH = m * (n - 1)
    hid(i, j) = (j - 1) * m + i
    vid(i, j) = nH + (j - 1) * (m - 1) + i
    nE = nH + (m - 1) * n

    # Crossing points on the edges (NaN if the edge is not crossed).
    px = fill(NaN, nE)
    py = fill(NaN, nE)
    for j in 1:n-1, i in 1:m
        z1 = Z[i, j]; z2 = Z[i, j+1]
        if ok(z1) && ok(z2) && hi(z1) != hi(z2)
            t = (v - z1) / (z2 - z1)
            e = hid(i, j)
            px[e] = x[j] + t * (x[j+1] - x[j])
            py[e] = y[i]
        end
    end
    for j in 1:n, i in 1:m-1
        z1 = Z[i, j]; z2 = Z[i+1, j]
        if ok(z1) && ok(z2) && hi(z1) != hi(z2)
            t = (v - z1) / (z2 - z1)
            e = vid(i, j)
            px[e] = x[j]
            py[e] = y[i] + t * (y[i+1] - y[i])
        end
    end

    # Segments in each cell, and for each edge the (at most two) segments
    # that end on it.
    segA = Int[]
    segB = Int[]
    nbr1 = zeros(Int, nE)
    nbr2 = zeros(Int, nE)
    function addseg!(a, b)
        push!(segA, a)
        push!(segB, b)
        s = length(segA)
        for e in (a, b)
            if nbr1[e] == 0
                nbr1[e] = s
            else
                nbr2[e] = s
            end
        end
    end
    for j in 1:n-1, i in 1:m-1
        zbl = Z[i, j]; zbr = Z[i, j+1]; ztr = Z[i+1, j+1]; ztl = Z[i+1, j]
        (ok(zbl) && ok(zbr) && ok(ztr) && ok(ztl)) || continue
        eb = hid(i, j); er = vid(i, j + 1); et = hid(i + 1, j); el = vid(i, j)
        crossed = [e for e in (eb, er, et, el) if !isnan(px[e])]
        if length(crossed) == 2
            addseg!(crossed[1], crossed[2])
        elseif length(crossed) == 4
            # Saddle: decide with the average of the corner values.
            centerhi = hi((zbl + zbr + ztr + ztl) / 4)
            if hi(zbl) == centerhi
                # bottom-left and top-right corners are connected through
                # the centre: cut off the other two corners.
                addseg!(eb, er)     # around the bottom-right corner
                addseg!(et, el)     # around the top-left corner
            else
                addseg!(el, eb)     # around the bottom-left corner
                addseg!(er, et)     # around the top-right corner
            end
        end
    end

    # Trace the segments into polylines: open lines first (they start on an
    # edge with only one segment, i.e. on the boundary or next to a NaN),
    # then the closed loops.
    nseg = length(segA)
    used = falses(nseg)
    function trace(e0, s0)
        pts = [e0]
        e = e0
        s = s0
        while s != 0 && !used[s]
            used[s] = true
            e = segA[s] == e ? segB[s] : segA[s]
            push!(pts, e)
            s = nbr1[e] == s ? nbr2[e] : nbr1[e]
        end
        return pts
    end
    for e in 1:nE
        if nbr1[e] != 0 && nbr2[e] == 0 && !used[nbr1[e]]
            pts = trace(e, nbr1[e])
            push!(lines, vcat(transpose(px[pts]), transpose(py[pts])))
        end
    end
    for s in 1:nseg
        if !used[s]
            pts = trace(segA[s], s)    # ends with segA[s] again: closed
            push!(lines, vcat(transpose(px[pts]), transpose(py[pts])))
        end
    end
    return lines
end
