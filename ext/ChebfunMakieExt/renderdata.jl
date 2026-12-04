# Is a MATLAB surface on a tensor grid (vectors x, y with X[i, j] = x[j],
# Y[i, j] = y[i])?  Returns (x, y, rows, cols) with NaN rows/columns removed,
# or nothing.
function _makie_tensorgrid(X, Y, Z)
    Z = _pmat(Z)
    isempty(Z) && return nothing
    m, n = size(Z)
    if _misvector(X) && _misvector(Y)
        x = vec(X); y = vec(Y)
    elseif size(X) == (m, n) && size(Y) == (m, n)
        x = X[1, :]; y = Y[:, 1]
        all(i -> isequal(X[i, :], x), 1:m) || return nothing
        all(j -> isequal(Y[:, j], y), 1:n) || return nothing
    else
        return nothing
    end
    cols = findall(isfinite, x)
    rows = findall(isfinite, y)
    return x[cols], y[rows], rows, cols
end

# Clip a polygon of (x, y, z) vertices to one side of a contour level.
function _makie_clip_level(poly, level, keep)
    result = eltype(poly)[]
    isempty(poly) && return result
    a = last(poly)
    for b in poly
        ina, inb = keep(a[3], level), keep(b[3], level)
        if ina != inb
            t = (level - a[3]) / (b[3] - a[3])
            push!(result, (a[1] + t * (b[1] - a[1]), a[2] + t * (b[2] - a[2]), level))
        end
        inb && push!(result, b)
        a = b
    end
    return result
end

# Plan-view faces on a mapped grid. For filled contours, split the cells
# that cross a level into triangles and clip them to the color bands.
function _makie_gridfaces(X, Y, C, levels = nothing)
    xs, ys, cs = Float64[], Float64[], Float64[]
    function addface(poly, color)
        length(poly) < 3 && return
        for (x, y, _) in poly
            push!(xs, x)
            push!(ys, y)
        end
        push!(xs, NaN)
        push!(ys, NaN)
        push!(cs, color)
    end
    m, n = size(C)
    for j in 1:n-1, i in 1:m-1
        inds = (CartesianIndex(i, j), CartesianIndex(i + 1, j),
                CartesianIndex(i + 1, j + 1), CartesianIndex(i, j + 1))
        cell = map(k -> (X[k], Y[k], C[k]), inds)
        all(p -> all(isfinite, p), cell) || continue
        z = map(last, cell)
        if levels === nothing
            addface(cell, sum(z) / 4)
        else
            lo, hi = extrema(z)
            firstBand = max(searchsortedlast(levels, lo), 1)
            lastBand = searchsortedlast(levels, hi)
            if firstBand == lastBand && lo >= levels[firstBand]
                addface(cell, levels[firstBand])
            else
                a, b, c, d = cell
                for triangle in ((a, b, c), (a, c, d)), k in firstBand:lastBand
                    poly = _makie_clip_level(triangle, levels[k], >=)
                    if k < length(levels)
                        poly = _makie_clip_level(poly, levels[k+1], <)
                    end
                    addface(poly, levels[k])
                end
            end
        end
    end
    return xs, ys, cs
end

# Grid lines of a MATLAB mesh (rows and columns of X, Y, Z) as one NaN-separated
# path.
function _makie_meshlines(X, Y, Z)
    Z = _pmat(Z)
    m, n = size(Z)
    Xm, Ym = _makie_gridcoordinates(X, Y, m, n)
    xs = Float64[]; ys = Float64[]; zs = Float64[]
    for i in 1:m
        append!(xs, Xm[i, :]); append!(ys, Ym[i, :]); append!(zs, Z[i, :])
        push!(xs, NaN); push!(ys, NaN); push!(zs, NaN)
    end
    for j in 1:n
        append!(xs, Xm[:, j]); append!(ys, Ym[:, j]); append!(zs, Z[:, j])
        push!(xs, NaN); push!(ys, NaN); push!(zs, NaN)
    end
    return xs, ys, zs
end

function _makie_gridcoordinates(X, Y, m, n)
    Xm = size(X) == (m, n) ? X : repeat(reshape(vec(X), 1, :), m, 1)
    Ym = size(Y) == (m, n) ? Y : repeat(vec(Y), 1, n)
    return Xm, Ym
end

_is3d(h::MStruct) = h.Type in ("surface", "stem", "scatter", "isosurface") ||
                    getfield_default(h, :_Quiver3D, false) ||
                    (h.Type == "contour" ? h.ZLocation == "data" :
                     (isfield(h, :ZData) && !isempty(h.ZData)))

# Top-down surfaces share Cartesian coordinates with their 2D overlays.
_makie_planarsurface(h::MStruct, ax::ChebAxes) =
    h.Type == "surface" && !getfield_default(h, :_Waterfall, false) && ax.props.View == [0.0, 90.0]

# Shaft and open arrowhead paths. quiver3 caps the head setback at 0.33 of
# the shaft length and sizes the heads against the longest axis span of the
# shafts (including their tips).
function _makie_quiverpaths(h, x, y, z, u, v, w)
    tx, ty, tz = x .+ u, y .+ v, z .+ w
    xs = vec(permutedims(hcat(x, tx, fill(NaN, length(x)))))
    ys = vec(permutedims(hcat(y, ty, fill(NaN, length(y)))))
    zs = vec(permutedims(hcat(z, tz, fill(NaN, length(z)))))
    if h.ShowArrowHead == "on" && h.MaxHeadSize > 0
        head = 0.33 * h.MaxHeadSize * max(_quiver_span(x, tx), _quiver_span(y, ty),
                                         _quiver_span(z, tz))
        for i in eachindex(u)
            len = hypot(u[i], v[i], w[i])
            isfinite(len) && len > 0 && all(isfinite, (tx[i], ty[i], tz[i])) || continue
            setback = min(head, 0.33 * len)
            scale = setback / len
            bx, by, bz = tx[i] - scale * u[i], ty[i] - scale * v[i], tz[i] - scale * w[i]
            horizontal = hypot(u[i], v[i])
            nx, ny = horizontal > 0 ? (-v[i] / horizontal, u[i] / horizontal) : (-1.0, 1.0)
            dx, dy = 0.25 * setback * nx, 0.25 * setback * ny
            append!(xs, (bx + dx, tx[i], bx - dx, NaN))
            append!(ys, (by + dy, ty[i], by - dy, NaN))
            append!(zs, (bz, tz[i], bz, NaN))
        end
    end
    return xs, ys, zs
end

function _ballfun_quiver_paths(x, y, z, u, v, w, headsize)
    tips = (x + u, y + v, z + w)
    sep = fill(NaN, length(x))
    if headsize == 0
        return map((base, tip) -> vec(permutedims(hcat(base, tip, sep))), (x, y, z), tips)
    end

    offsets = map(u, v, w) do dx, dy, dz
        horizontal = hypot(dx, dy)
        if horizontal == 0
            return (headsize * abs(dz) / 3, 0.0, 0.0)
        end
        width = headsize * hypot(horizontal, dz) / 3
        return (-width * dy / horizontal, width * dx / horizontal, 0.0)
    end
    return map((base, tip, delta, k) -> begin
        center = tip - headsize * delta
        offset = getindex.(offsets, k)
        vec(permutedims(hcat(base, tip, sep, center + offset, tip, center - offset, sep)))
    end, (x, y, z), tips, (u, v, w), (1, 2, 3))
end

