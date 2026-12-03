# RecipesBase recipes: a `ChebAxes` (the data of a MATLAB plot) becomes Plots
# series, and CHEBFUN objects (and the lower-level FUN / tech classes) are
# plotted with `plot(f, args...)` through `Chebfun.plot`.
#
# Colours: graphics objects whose colour came from MATLAB's ColorOrder are
# grouped by their colour index.  The first object of a group with
# HandleVisibility 'on' (for Chebfun plots, the legend 'dummy' line) is a
# primary Plots series with an automatic colour; the other objects of the group
# are non-primary series, which Plots draws in the colour of the preceding
# primary series.  So `plot(f); plot!(g)` cycles colours as MATLAB does with
# `hold on`, and labels (`label = "f"`) end up in the legend once per column.
# Explicit MATLAB colours are passed as hex strings.


const _PLOTS_LINESTYLES = Dict("-" => :solid, "--" => :dash, ":" => :dot, "-." => :dashdot)
const _PLOTS_MARKERS = Dict("o" => :circle, "+" => :cross, "*" => :star6, "." => :circle,
                            "x" => :xcross, "_" => :hline, "|" => :vline,
                            "square" => :rect, "diamond" => :diamond, "^" => :utriangle,
                            "v" => :dtriangle, ">" => :rtriangle, "<" => :ltriangle,
                            "pentagram" => :star5, "hexagram" => :hexagon)

# An RGB vector as a hex colour string (understood by Plots.jl).
_plots_color(c::AbstractVector{<:Real}) =
    "#" * join(string(round(Int, 255 * clamp(x, 0, 1)); base = 16, pad = 2) for x in c)
_plots_color(c) = nothing

# A MATLAB colormap (an m x 3 matrix) as a vector of hex colours, or a named
# Plots colour gradient.
function _plots_cmap(cm)
    cm isa AbstractMatrix && return [_plots_color(cm[k, :]) for k in 1:size(cm, 1)]
    cm in ("parula", :parula) && return nothing
    cm in ("gray", :gray) && return _plots_cmap(repeat(linspace(0, 1, 256), 1, 3))
    return Symbol(cm)
end

# Is a MATLAB surface on a tensor grid (vectors x, y with X[i, j] = x[j],
# Y[i, j] = y[i])?  Returns (x, y, rows, cols) with NaN rows/columns removed,
# or nothing.
function _plots_tensorgrid(X, Y, Z)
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
function _plots_clip_level(poly, level, keep)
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
function _plots_gridfaces(X, Y, C, levels = nothing)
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
                    poly = _plots_clip_level(triangle, levels[k], >=)
                    if k < length(levels)
                        poly = _plots_clip_level(poly, levels[k+1], <)
                    end
                    addface(poly, levels[k])
                end
            end
        end
    end
    return xs, ys, cs
end

function _plots_gridface_series!(out, ax, args, cmap; alpha = 1.0, clims = Tuple(get(ax, "CLim")))
    x, y, colors = args
    isempty(colors) && return
    d = Dict{Symbol,Any}(:fillalpha => alpha, :linealpha => alpha, :linewidth => 0.5,
                         :clims => clims, :colorbar => false, :colorbar_entry => false)
    if cmap isa AbstractVector
        # Match each polygon border to its face to cover antialiasing gaps.
        # The rows of a MATLAB colormap are discrete colors.
        lo, hi = clims
        n = length(cmap)
        palette = map(colors) do c
            k = min(floor(Int, n * clamp((c - lo) / (hi - lo), 0, 1)) + 1, n)
            cmap[k]
        end
        d[:fillcolor] = d[:linecolor] = palette
    else
        d[:fill_z] = d[:line_z] = colors
        cmap === nothing || (d[:seriescolor] = cmap)
    end
    push!(out, (d, Dict{Symbol,Any}(:seriestype => :shape), (x, y)))
end

# Grid lines of a MATLAB mesh (rows and columns of X, Y, Z) as one NaN-separated
# path.
function _plots_meshlines(X, Y, Z)
    Z = _pmat(Z)
    m, n = size(Z)
    Xm, Ym = _plots_gridcoordinates(X, Y, m, n)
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

function _plots_gridcoordinates(X, Y, m, n)
    Xm = _misvector(X) ? repeat(reshape(vec(X), 1, :), m, 1) : X
    Ym = _misvector(Y) ? repeat(vec(Y), 1, n) : Y
    return Xm, Ym
end

_is3d(h::MStruct) = h.Type in ("surface", "stem", "scatter", "isosurface") ||
                    (h.Type == "contour" ? h.ZLocation == "data" :
                     (isfield(h, :ZData) && !isempty(h.ZData)))

# Flat maps and top-down truecolor surfaces share the 2D coordinates of
# their overlays. Draw the latter without GR's 3D mesh lighting.
_plots_planarsurface(h::MStruct, ax::ChebAxes) =
    h.Type == "surface" && ax.props.View == [0.0, 90.0] &&
    (_isrgbdata(h.CData) || all(z -> iszero(z) || isnan(z), h.ZData))

function _plots_palette(cmap)
    colors = _plots_cmap(cmap)
    if colors isa AbstractVector
        return colors
    elseif colors === nothing
        return _plots_cmap(_SPHEREFUN_PARULA)
    elseif colors == :hsv
        return _plots_cmap(_matlab_hsv(256))
    elseif colors == :winter
        t = linspace(0, 1, 256)
        return _plots_cmap(hcat(zeros(256), t, 1 .- t ./ 2))
    end
    palette = try
        PlotUtils.palette(colors, 256)
    catch err
        err isa ErrorException && startswith(err.msg, "Unknown ColorScheme") || rethrow()
        return _plots_cmap(_SPHEREFUN_PARULA)
    end
    return ["#" * lowercase(PlotUtils.hex(c)) for c in palette]
end

function _plots_scaledcolor(palette, c, lo, hi)
    lo == hi && return first(palette)
    t = clamp((c - lo) / (hi - lo), 0, 1)
    return palette[min(floor(Int, t * length(palette)) + 1, length(palette))]
end

# Supply explicit face colors so CData can vary independently of the geometry.
function _plots_surfacefaces(h::MStruct, ax::ChebAxes, X, Y, Z, C)
    rgb = _isrgbdata(C)
    fixed = _plots_color(h.FaceColor)
    palette = rgb || fixed !== nothing ? String[] : _plots_palette(ax.props.Colormap)
    direct = getfield_default(h, :CDataMapping, "scaled") == "direct"
    lo, hi = rgb || fixed !== nothing || direct ? (0.0, 1.0) : get(ax, "CLim")
    interpolate = h.FaceColor == "interp"
    pixels = rgb ? reshape(C, :, 3) : nothing
    rgbscale = eltype(C) <: Union{UInt8,UInt16} ? typemax(eltype(C)) : 1
    faces = NTuple{4,Int}[]
    colors = String[]
    m, n = size(Z)
    for j in 1:n-1, i in 1:m-1
        k = i + (j - 1) * m
        face = (k, k + m, k + m + 1, k + 1)
        all(v -> isfinite(X[v]) && isfinite(Y[v]) && isfinite(Z[v]), face) || continue
        color = if fixed !== nothing
            fixed
        elseif rgb
            channels = interpolate ? [sum(v -> Float64(pixels[v, ch]), face) / 4 for ch in 1:3] :
                                     pixels[k, :]
            all(isfinite, channels) || continue
            _plots_color(channels ./ rgbscale)
        else
            c = interpolate ? sum(v -> C[v], face) / 4 : C[k]
            isfinite(c) || continue
            direct ? palette[floor(Int, clamp(c, 1, length(palette)))] :
                     _plots_scaledcolor(palette, c, lo, hi)
        end
        push!(faces, face)
        push!(colors, color)
    end
    return faces, colors
end

# Shaft and open arrowhead paths. quiver3 caps the head setback at 0.33 of
# the shaft length and sizes the heads against the longest axis span of the
# shafts (including their tips).
function _plots_quiverpaths(h, x, y, z, u, v, w)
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

# Clip a triangle or polygon at one scalar contour level. Each vertex holds
# the mapped x and y coordinates and the scalar value on the parameter grid.
function _plots_clipcontour(vertices, level, lower)
    result = NTuple{3,Float64}[]
    isempty(vertices) && return result
    a = last(vertices)
    ainside = (a[3] >= level) == lower
    for b in vertices
        binside = (b[3] >= level) == lower
        if ainside != binside
            t = (level - a[3]) / (b[3] - a[3])
            push!(result, (a[1] + t * (b[1] - a[1]), a[2] + t * (b[2] - a[2]), level))
        end
        binside && push!(result, b)
        a, ainside = b, binside
    end
    return result
end

# Piecewise linear filled bands on the mapped grid. The backend's native
# contour recipe requires a tensor grid, so split each cell into triangles
# and clip their polygons where a band intersects them.
function _plots_mappedfill(h, X, Y, Z, palette, lo, hi, plane)
    levels = h.LevelList
    auto = getfield_default(h, :_AutoLevels, false)
    xs = Float64[]; ys = Float64[]
    faces = Vector{Int}[]
    colors = String[]
    m, n = size(Z)
    bandcolors = [_plots_scaledcolor(palette, c, lo, hi) for c in levels]
    below = _plots_scaledcolor(palette, lo, lo, hi)
    for j in 1:n-1, i in 1:m-1
        k = i + (j - 1) * m
        cell = (k, k + m, k + m + 1, k + 1)
        all(v -> isfinite(Z[v]), cell) || continue
        for triangle in ((cell[1], cell[2], cell[3]), (cell[1], cell[3], cell[4]))
            vertices = map(v -> (Float64(X[v]), Float64(Y[v]), Float64(Z[v])), triangle)
            a, b, c = vertices
            # A collapsed mapped triangle has no area to fill.
            (b[1] - a[1]) * (c[2] - a[2]) == (b[2] - a[2]) * (c[1] - a[1]) && continue
            low, high = extrema(last, vertices)
            firstband = searchsortedlast(levels, low)
            lastband = searchsortedlast(levels, high)
            for band in max(firstband, auto ? 0 : 1):lastband
                poly = band > firstband ? _plots_clipcontour(vertices, levels[band], true) : vertices
                band < lastband && (poly = _plots_clipcontour(poly, levels[band + 1], false))
                length(poly) >= 3 || continue
                firstvertex = length(xs) + 1
                for (x, y, _) in poly
                    push!(xs, x); push!(ys, y)
                end
                if plane === nothing
                    push!(xs, NaN); push!(ys, NaN)
                else
                    push!(faces, collect(firstvertex:length(xs)))
                end
                push!(colors, band == 0 ? below : bandcolors[band])
            end
        end
    end
    isempty(colors) && return nothing
    d = Dict{Symbol,Any}(:fillcolor => colors, :linewidth => 0, :colorbar => false)
    if plane === nothing
        d[:linecolor] = colors
        return d, Dict{Symbol,Any}(:seriestype => :shape), (xs, ys)
    end
    return d, Dict{Symbol,Any}(:seriestype => :mesh3d, :connections => faces),
           (xs, ys, fill(plane, length(xs)))
end

# Contour vertices lie on grid edges. Interpolate the mapped coordinates
# along those same edges.
function _plots_contourcoordinate(A, col, row)
    i, j = floor(Int, row), floor(Int, col)
    if row != i
        return A[i, j] + (row - i) * (A[i + 1, j] - A[i, j])
    elseif col != j
        return A[i, j] + (col - j) * (A[i, j + 1] - A[i, j])
    end
    return A[i, j]
end

function _plots_mappedcontour!(out, h, ax, Z, plane)
    m, n = size(Z)
    X, Y = _plots_gridcoordinates(h.XData, h.YData, m, n)
    size(X) == size(Y) == size(Z) || return out
    vals = map((x, y, z) -> all(isfinite, (x, y, z)) ? z : NaN, X, Y, Z)
    palette = _plots_palette(ax.props.Colormap)
    lo, hi = get(ax, "CLim")
    if getfield_default(h, :Fill, "off") == "on"
        fillseries = _plots_mappedfill(h, X, Y, vals, palette, lo, hi, plane)
        fillseries === nothing || push!(out, fillseries)
    end
    (h.LineColor == "none" || h.LineStyle == "none") && return out
    rows, cols = collect(1.0:m), collect(1.0:n)
    showtext = getfield_default(h, :ShowText, "off") == "on"
    for level in h.LevelList
        xs = Float64[]; ys = Float64[]
        midpoints = Int[]
        for line in _c2v_contourlines(cols, rows, vals, level)
            showtext && push!(midpoints, length(xs) + cld(size(line, 2), 2))
            for (col, row) in eachcol(line)
                push!(xs, _plots_contourcoordinate(X, col, row))
                push!(ys, _plots_contourcoordinate(Y, col, row))
            end
            push!(xs, NaN); push!(ys, NaN)
        end
        isempty(xs) && continue
        color = h.LineColor isa AbstractVector ? _plots_color(h.LineColor) :
                                                _plots_scaledcolor(palette, level, lo, hi)
        d = Dict{Symbol,Any}(:seriescolor => color, :linewidth => 2 * h.LineWidth,
                             :linestyle => _PLOTS_LINESTYLES[h.LineStyle])
        height = h.ZLocation == "data" ? level : plane
        f = Dict{Symbol,Any}(:seriestype => height === nothing ? :path : :path3d)
        push!(out, (d, f, height === nothing ? (xs, ys) : (xs, ys, fill(height, length(xs)))))
        if height === nothing && !isempty(midpoints)
            _plots_contourlabels!(out, xs[midpoints], ys[midpoints],
                                  fill(@sprintf("%g", level), length(midpoints)))
        end
    end
    return out
end

# The Plots series of one graphics object: a vector of
# (defaults, forced attributes, data args) triples.
function _plots_series(h::MStruct, ax::ChebAxes)
    out = Tuple{Dict{Symbol,Any},Dict{Symbol,Any},Tuple}[]
    t = h.Type
    if t in ("line", "animatedline")
        h.Visible == "off" && return out
        nodata = isempty(h.XData)
        noline = h.LineStyle == "none"
        nomark = h.Marker == "none"
        (noline && nomark && h.HandleVisibility != "on") && return out
        nodata && return out
        d = Dict{Symbol,Any}(); f = Dict{Symbol,Any}()
        dim3 = !isempty(h.ZData)
        if noline && !nomark
            f[:seriestype] = dim3 ? :scatter3d : :scatter
        else
            f[:seriestype] = dim3 ? :path3d : :path
            d[:linestyle] = noline ? :solid : _PLOTS_LINESTYLES[h.LineStyle]
            d[:linewidth] = 2 * h.LineWidth
        end
        if !nomark
            d[:markershape] = _PLOTS_MARKERS[h.Marker]
            d[:markersize] = h.Marker == "." ? h.MarkerSize / 3 : h.MarkerSize / 1.5
            # (MATLAB draws hollow markers unless MarkerFaceColor is set; GR
            # does not draw hollow markers reliably, so they are filled.)
            mfc = h.MarkerFaceColor
            if mfc isa AbstractVector
                d[:markercolor] = _plots_color(mfc)
            end
        end
        if !(isfield(h, :_ColorIndex) && h._ColorIndex > 0)
            # (Automatic ColorOrder colours are left to Plots, see above.)
            c = _plots_color(h.Color)
            c === nothing || (d[:seriescolor] = c)
        end
        args = dim3 ? (h.XData, h.YData, h.ZData) : (h.XData, h.YData)
        push!(out, (d, f, args))
    elseif t == "patch"
        h.Visible == "off" && return out
        d = Dict{Symbol,Any}(); f = Dict{Symbol,Any}(:seriestype => :shape)
        fc = _plots_color(h.FaceColor)
        fc === nothing || (d[:fillcolor] = fc)
        ec = _plots_color(h.EdgeColor)
        d[:linecolor] = ec === nothing ? :black : ec
        h.FaceAlpha isa Real && (d[:fillalpha] = h.FaceAlpha)
        push!(out, (d, f, (h.XData, h.YData)))
    elseif t == "surface"
        h.Visible == "off" && return out
        X, Y, Z = h.XData, h.YData, _pmat(h.ZData)
        isempty(Z) && return out
        rgb = _isrgbdata(h.CData)
        C = rgb ? h.CData : _pmat(h.CData)
        meshcolors = rgb || getfield_default(h, :_MeshFaceColors, false)
        fcol = h.FaceColor
        cmap = _plots_cmap(ax.props.Colormap)
        planar = _plots_planarsurface(h, ax)
        if fcol != "none" && !(fcol isa AbstractVector && h.EdgeColor == "flat" && fcol == [1, 1, 1] &&
                               h.FaceAlpha == 1)
            # Faces:
            g = rgb ? nothing : _plots_tensorgrid(X, Y, Z)
            d = Dict{Symbol,Any}(); f = Dict{Symbol,Any}()
            if ax.props.View == [0.0, 90.0] && g !== nothing
                # Seen from above: a heatmap of the colour data.
                x, y, rows, cols = g
                f[:seriestype] = :heatmap
                cmap === nothing || (d[:seriescolor] = cmap)
                ax.props.CLimMode == "manual" && (d[:clims] = Tuple(ax.props.CLim))
                h.FaceAlpha isa Real && (d[:fillalpha] = h.FaceAlpha)
                push!(out, (d, f, (x, y, C[rows, cols])))
            elseif !meshcolors && ax.props.View == [0.0, 90.0] && size(X) == size(Y) == size(Z)
                alpha = h.FaceAlpha isa Real ? h.FaceAlpha : 1.0
                faceMap = fcol isa AbstractVector ? fill(_plots_color(fcol), 2) : cmap
                clims = Tuple(get(ax, "CLim"))
                levels = cmap isa AbstractVector && length(cmap) == 2 && !(fcol isa AbstractVector) ?
                         [-Inf, sum(clims) / 2] : nothing
                _plots_gridface_series!(out, ax, _plots_gridfaces(X, Y, C, levels), faceMap; alpha, clims)
            elseif g !== nothing || (!meshcolors && size(X) == size(Y) == size(Z))
                args = if g === nothing
                    (X, Y, Z)
                else
                    x, y, rows, cols = g
                    (x, y, Z[rows, cols])
                end
                f[:seriestype] = :surface
                if fcol isa AbstractVector
                    c = _plots_color(fcol)
                    d[:seriescolor] = [c, c]
                else
                    cmap === nothing || (d[:seriescolor] = cmap)
                    if size(C) == size(Z)
                        d[:fill_z] = g === nothing ? C : C[g[3], g[4]]
                        d[:clims] = Tuple(get(ax, "CLim"))
                    end
                end
                h.FaceAlpha isa Real && (d[:fillalpha] = h.FaceAlpha)
                d[:colorbar] = false
                push!(out, (d, f, args))
            elseif size(Z) == (size(C, 1), size(C, 2))
                Xm, Ym = _plots_gridcoordinates(X, Y, size(Z)...)
                faces, colors = _plots_surfacefaces(h, ax, Xm, Ym, Z, C)
                d[:fillcolor] = colors
                d[:linewidth] = 0
                d[:colorbar] = false
                h.FaceAlpha isa Real && (d[:fillalpha] = h.FaceAlpha)
                if planar
                    f[:seriestype] = :shape
                    d[:linecolor] = colors
                    # Cover antialiasing gaps between opaque truecolor faces.
                    rgb && h.FaceAlpha == 1 && (d[:linewidth] = 0.5)
                    xs = Float64[]; ys = Float64[]
                    for face in faces
                        for vertex in face
                            push!(xs, Xm[vertex]); push!(ys, Ym[vertex])
                        end
                        push!(xs, NaN); push!(ys, NaN)
                    end
                    push!(out, (d, f, (xs, ys)))
                else
                    f[:seriestype] = :mesh3d
                    f[:connections] = faces
                    d[:linecolor] = :black
                    isempty(faces) || push!(out, (d, f, (vec(Xm), vec(Ym), vec(Z))))
                end
            end
        end
        if h.EdgeColor != "none" && !(h.EdgeAlpha isa Real && h.EdgeAlpha == 0)
            # Edges (MATLAB mesh lines):
            xs, ys, zs = _plots_meshlines(X, Y, Z)
            d = Dict{Symbol,Any}(); f = Dict{Symbol,Any}(:seriestype => planar ? :path : :path3d)
            if h.EdgeColor isa AbstractVector
                d[:seriescolor] = _plots_color(h.EdgeColor)
            else
                d[:line_z] = zs
                cmap === nothing || (d[:seriescolor] = cmap)
            end
            d[:linewidth] = 2 * h.LineWidth
            h.EdgeAlpha isa Real && (d[:linealpha] = h.EdgeAlpha)
            d[:colorbar] = false
            push!(out, (d, f, planar ? (xs, ys) : (xs, ys, zs)))
        end
    elseif t == "arrowshape"
        h.Visible == "off" && return out
        p = h.Position
        d = Dict{Symbol,Any}(); f = Dict{Symbol,Any}(:seriestype => :path, :arrow => true)
        if !(isfield(h, :_ColorIndex) && h._ColorIndex > 0)
            c = _plots_color(h.Color)
            c === nothing || (d[:seriescolor] = c)
        end
        d[:linewidth] = 2 * h.LineWidth
        push!(out, (d, f, ([p[1], p[1] + p[3]], [p[2], p[2] + p[4]])))
    elseif t == "quiver"
        h.Visible == "off" && return out
        x, y, z, u, v, w = _quiver_scaled(h)
        dim3 = !isempty(z)
        d = Dict{Symbol,Any}()
        if !(isfield(h, :_ColorIndex) && h._ColorIndex > 0)
            d[:seriescolor] = _plots_color(h.Color)
        end
        showhead = h.ShowArrowHead in ("on", true)
        if h.LineStyle != "none"
            line = copy(d)
            line[:linewidth] = 2 * h.LineWidth
            line[:linestyle] = _PLOTS_LINESTYLES[h.LineStyle]
            if !dim3 && showhead && h.Marker == "none" && h.LineStyle == "-"
                f = Dict{Symbol,Any}(:seriestype => :quiver, :quiver => (u, v))
                push!(out, (line, f, (x, y)))
            elseif dim3
                f = Dict{Symbol,Any}(:seriestype => :path3d)
                push!(out, (line, f, _plots_quiverpaths(h, x, y, z, u, v, w)))
            else
                # Shafts are NaN-separated segments.
                segments(p, dp) = vec(permutedims(hcat(p, p .+ dp, fill(NaN, length(p)))))
                f = Dict{Symbol,Any}(:seriestype => :path, :arrow => showhead)
                push!(out, (line, f, (segments(x, u), segments(y, v))))
            end
        end
        if h.Marker != "none"
            d[:markershape] = _PLOTS_MARKERS[h.Marker]
            d[:markersize] = h.Marker == "." ? h.MarkerSize / 3 : h.MarkerSize / 1.5
            f = Dict{Symbol,Any}(:seriestype => dim3 ? :scatter3d : :scatter)
            push!(out, (d, f, dim3 ? (x, y, z) : (x, y)))
        end
    elseif t == "contour"
        # SURFC inserts a separate contour object beneath its surface.
        (h.Visible == "off" || getfield_default(h, :_FromSurfc, false)) && return out
        isempty(h.LevelList) && return out
        g = _plots_tensorgrid(h.XData, h.YData, h.ZData)
        ordered = g !== nothing && all(>(0), diff(g[1])) && all(>(0), diff(g[2]))
        spherecontour = getfield_default(h, :_FromSphereFun, false)
        underlay = spherecontour && h.ZLocation == "zmin" &&
                   any(c -> c !== h && _is3d(c) && !_plots_planarsurface(c, ax), ax.children)
        if g === nothing && !spherecontour
            _plots_mapped_contour!(out, h, ax)
            return out
        elseif !ordered || underlay || h.ZLocation == "data"
            plane = underlay ? get(ax, "ZLim")[1] : nothing
            return _plots_mappedcontour!(out, h, ax, _pmat(h.ZData), plane)
        end
        x, y, rows, cols = g
        d = Dict{Symbol,Any}(); f = Dict{Symbol,Any}()
        f[:seriestype] = :contour
        d[:levels] = h.LevelList
        d[:contour_labels] = getfield_default(h, :ShowText, "off") == "on"
        getfield_default(h, :Fill, "off") == "on" && (d[:fillrange] = true)
        lc = _plots_color(h.LineColor)
        lc === nothing || (d[:seriescolor] = lc)
        cmap = _plots_cmap(ax.props.Colormap)
        (lc === nothing && cmap !== nothing) && (d[:seriescolor] = cmap)
        push!(out, (d, f, (x, y, _pmat(h.ZData)[rows, cols])))
    elseif t == "rectangle"
        h.Visible == "off" && return out
        p = h.Position
        d = Dict{Symbol,Any}(); f = Dict{Symbol,Any}(:seriestype => :path)
        d[:seriescolor] = _plots_color(h.EdgeColor)
        d[:linewidth] = 2 * h.LineWidth
        push!(out, (d, f, ([p[1], p[1] + p[3], p[1] + p[3], p[1], p[1]],
                           [p[2], p[2], p[2] + p[4], p[2] + p[4], p[2]])))
    elseif t == "stem"
        h.Visible == "off" && return out
        x = vec(h.XData); y = vec(h.YData); z = vec(h.ZData)
        base = ax.props.ZScale == "log" ? minimum(filter(>(0), z); init = 1.0) : h.BaseValue
        xs = vec(permutedims(hcat(x, x, fill(NaN, length(x)))))
        ys = vec(permutedims(hcat(y, y, fill(NaN, length(y)))))
        zs = vec(permutedims(hcat(fill(base, length(z)), z, fill(NaN, length(z)))))
        c = _plots_color(h.Color)
        push!(out, (Dict{Symbol,Any}(:seriescolor => c), Dict{Symbol,Any}(:seriestype => :path3d),
                     (xs, ys, zs)))
        mc = _plots_color(h.MarkerFaceColor)
        push!(out, (Dict{Symbol,Any}(:seriescolor => c, :markershape => :circle,
                                     :markersize => h.MarkerSize / 1.5,
                                     :markercolor => mc === nothing ? c : mc),
                    Dict{Symbol,Any}(:seriestype => :scatter3d), (x, y, z)))
    elseif t == "scatter"
        h.Visible == "off" && return out
        d = Dict{Symbol,Any}(:marker_z => h.CData, :markershape => :circle,
                             :markersize => sqrt(h.SizeData) / 1.5)
        cmap = _plots_cmap(ax.props.Colormap)
        cmap === nothing || (d[:seriescolor] = cmap)
        push!(out, (d, Dict{Symbol,Any}(:seriestype => :scatter3d), (h.XData, h.YData, h.ZData)))
    end
    # ("text" objects become annotations; "isosurface" objects are not drawn.)
    return out
end

function _plots_mapped_contour!(out, h, ax)
    X, Y, Z = h.XData, h.YData, _pmat(h.ZData)
    size(X) == size(Y) == size(Z) || return
    isempty(h.LevelList) && return
    cmap = _plots_cmap(ax.props.Colormap)
    clims = Tuple(get(ax, "CLim"))
    if h.Fill == "on"
        _plots_gridface_series!(out, ax, _plots_gridfaces(X, Y, Z, h.LevelList), cmap; clims)
    end
    (h.LineStyle == "none" || h.LineColor == "none") && return
    C = _mcontour_matrix(h)
    isempty(C) && return
    x, y, z = Float64[], Float64[], Float64[]
    showtext = h.ShowText == "on" && h.ZLocation != "data"
    midpoints = Int[]
    labels = String[]
    k = 1
    while k <= size(C, 2)
        level, count = C[:, k]
        idx = k+1:k+Int(count)
        if showtext
            push!(midpoints, length(x) + cld(length(idx), 2))
            push!(labels, @sprintf("%g", level))
        end
        append!(x, view(C, 1, idx))
        append!(y, view(C, 2, idx))
        append!(z, fill(level, length(idx)))
        push!(x, NaN)
        push!(y, NaN)
        push!(z, NaN)
        k = last(idx) + 1
    end
    d = Dict{Symbol,Any}(:linestyle => _PLOTS_LINESTYLES[h.LineStyle], :linewidth => 2 * h.LineWidth,
                         :colorbar => false, :colorbar_entry => false, :clims => clims)
    color = _plots_color(h.LineColor)
    if color === nothing
        d[:line_z] = z
        cmap === nothing || (d[:seriescolor] = cmap)
    else
        d[:seriescolor] = color
    end
    dim3 = h.ZLocation == "data"
    push!(out, (d, Dict{Symbol,Any}(:seriestype => dim3 ? :path3d : :path),
                dim3 ? (x, y, z) : (x, y)))
    isempty(labels) || _plots_contourlabels!(out, x[midpoints], y[midpoints], labels)
end

function _plots_contourlabels!(out, x, y, labels)
    d = Dict{Symbol,Any}(:series_annotations => labels, :markersize => 0, :markerstrokewidth => 0)
    push!(out, (d, Dict{Symbol,Any}(:seriestype => :scatter), (x, y)))
end

# All series of a ChebAxes, ordered so that each colour group starts with its
# primary series: a vector of (defaults, forced, args) triples.
function _plots_allseries(ax::ChebAxes, attrs = Dict{Symbol,Any}())
    children = ax.children
    groupKey(h) = (isfield(h, :_ColorIndex) && h._ColorIndex > 0) ? h._ColorIndex : 0
    done = falses(length(children))
    order = Tuple{MStruct,Bool}[]          # (object, primary)
    for (i, h) in enumerate(children)
        done[i] && continue
        g = groupKey(h)
        if g == 0
            push!(order, (h, h.Type != "text" && isfield(h, :HandleVisibility) &&
                             h.HandleVisibility == "on"))
            done[i] = true
            continue
        end
        members = [k for k in i:length(children) if !done[k] && groupKey(children[k]) == g]
        prim = findfirst(k -> children[k].HandleVisibility == "on", members)
        prim === nothing && (prim = 1)
        push!(order, (children[members[prim]], true))
        for (j, k) in enumerate(members)
            j == prim || push!(order, (children[k], false))
            done[k] = true
        end
    end
    specs = Tuple{Dict{Symbol,Any},Dict{Symbol,Any},Tuple}[]
    legend = ax.props.Legend
    nprim = 0
    for (h, primary) in order
        # A component can render its own graphics objects using active recipe attributes.
        ss = isfield(h, :_PlotSeries) ? h._PlotSeries(h, ax, attrs, PlotUtils) :
             _plots_series(h, ax)
        isempty(ss) && continue
        for (k, (d, f, args)) in enumerate(ss)
            isprim = primary && k == 1
            f[:primary] = isprim
            if isprim
                nprim += 1
                if legend !== nothing && nprim <= length(legend)
                    d[:label] = legend[nprim]
                else
                    d[:label] = ""
                end
            else
                f[:label] = ""
            end
            push!(specs, (d, f, args))
        end
    end
    return specs
end

RecipesBase.@recipe function _chebaxes_recipe(ax::ChebAxes)
    p = ax.props
    is3d = any(h -> _is3d(h) && !_plots_planarsurface(h, ax), ax.children)
    if p.XLimMode == "manual"
        xlims --> Tuple(p.XLim)
    end
    if p.YLimMode == "manual"
        ylims --> Tuple(p.YLim)
    end
    if is3d && p.ZLimMode == "manual"
        zlims --> Tuple(p.ZLim)
    end
    p.XScale == "log" && (xscale --> :log10)
    p.YScale == "log" && (yscale --> :log10)
    is3d && p.ZScale == "log" && (zscale --> :log10)
    isempty(p.Title) || (title --> p.Title)
    isfield(p, :TitleFontSize) && (titlefontsize --> p.TitleFontSize)
    isempty(p.XLabel) || (xguide --> p.XLabel)
    isempty(p.YLabel) || (yguide --> p.YLabel)
    (is3d && !isempty(p.ZLabel)) && (zguide --> p.ZLabel)
    grid --> (p.XGrid == "on")
    p.YDir == "reverse" && (yflip --> true)
    p.XTick === nothing || (xticks --> p.XTick)
    p.YTick === nothing || (yticks --> p.YTick)
    if p.Visible == "off"
        framestyle --> :none
    end
    if p.DataAspectRatioMode == "manual" && p.DataAspectRatio[1] == p.DataAspectRatio[2]
        aspect_ratio --> :equal
    elseif p.PlotBoxAspectRatioMode == "manual" && p.XLimMode == "manual" &&
           p.YLimMode == "manual" && p.PlotBoxAspectRatio[1] == p.PlotBoxAspectRatio[2] &&
           p.XLim[2] - p.XLim[1] == p.YLim[2] - p.YLim[1]
        # (axis square with equal ranges)
        aspect_ratio --> :equal
    end
    if is3d
        # MATLAB measures the azimuth from the negative y-axis, Plots from the
        # positive x-axis.
        camera --> (p.View[1] + 90, p.View[2])
    end
    p.Legend === nothing || (legend --> true)

    # Text objects:
    texts = [h for h in ax.children if h.Type == "text" && h.Visible == "on"]
    if !isempty(texts) && !is3d
        annotations --> [(h.Position[1], h.Position[2],
                          (h.String, round(Int, h.FontSize),
                           h.HorizontalAlignment == "center" ? :hcenter :
                           Symbol(h.HorizontalAlignment)))
                         for h in texts]
    end

    for (d, f, args) in _plots_allseries(ax, plotattributes)
        RecipesBase.@series begin
            for (k, v) in d
                RecipesBase.is_explicit(plotattributes, k) || (plotattributes[k] = v)
            end
            for (k, v) in f
                plotattributes[k] = v
            end
            args
        end
    end
end

# plot(f, args...) for CHEBFUNs (and the lower-level classes): MATLAB-style
# arguments are accepted (plot(f, "r--"), plot(f, g), plot(f, "interval",
# [a, b]), plot(f, "LineWidth", 2), ...); Plots keyword attributes override.
RecipesBase.@recipe _chebfun_recipe(f::AbstractChebfun, args...) = plot(ChebAxes(), f, args...)
RecipesBase.@recipe _onefun_recipe(f::OneFun, args...) = plot(ChebAxes(), f, args...)
RecipesBase.@recipe _fun_recipe(f::Fun, args...) = plot(ChebAxes(), f, args...)
