# Translate recorded graphics to Makie primitives. Sampling and MATLAB
# handle properties stay in the graphics layer.

const _MAKIE_LINESTYLES = Dict("-" => nothing, "--" => :dash, ":" => :dot, "-." => :dashdot)
const _MAKIE_MARKERS = Dict("o" => :circle, "." => :circle, "+" => '+', "*" => :star6,
    "x" => '×', "_" => '−', "|" => '|', "square" => :rect, "diamond" => :diamond,
    "^" => :utriangle, "v" => :dtriangle, ">" => :rtriangle, "<" => :ltriangle,
    "pentagram" => :star5, "hexagram" => :hexagon)

_makie_color(c::AbstractVector{<:Real}) = Makie.RGBf(clamp.(c, 0, 1)...)
_makie_color(c) = :black
_makie_alpha(a) = a isa Real ? a : 1.0

function _makie_palette(cm)
    cm isa AbstractMatrix && return [_makie_color(row) for row in eachrow(cm)]
    cm in ("parula", :parula) && return _makie_palette(_SPHEREFUN_PARULA)
    cm in ("gray", :gray) && return Makie.RGBf.(range(0, 1; length = 256))
    cm in ("hsv", :hsv) && return _makie_palette(_matlab_hsv(256))
    if cm in ("winter", :winter)
        t = linspace(0, 1, 256)
        return _makie_palette(hcat(zeros(256), t, 1 .- t ./ 2))
    end
    try
        return Makie.to_colormap(cm isa AbstractString ? Symbol(cm) : cm)
    catch err
        err isa ErrorException || err isa ArgumentError || rethrow()
        return _makie_palette(_SPHEREFUN_PARULA)
    end
end

function _makie_scaledcolor(palette, c, lo, hi)
    isnan(c) && return Makie.RGBAf(0, 0, 0, 0)
    hi > lo || return first(palette)
    t = clamp((c - lo) / (hi - lo), 0, 1)
    return palette[min(floor(Int, t * length(palette)) + 1, length(palette))]
end

struct _MakieLayer
    draw!::Function
    args::Tuple
    attributes::NamedTuple
end

_makie_layer(draw!, args...; attributes...) = _MakieLayer(draw!, args, (; attributes...))

function _makie_label(layer::_MakieLayer, label)
    return _MakieLayer(layer.draw!, layer.args, merge(layer.attributes, (; label)))
end

_makie_positive(x) = map(v -> v > 0 ? v : NaN, x)

# Makie can transform provisional limits before the axis has data limits.
const _MAKIE_NEGATIVE_LOG = Makie.ReversibleScale(x -> x < 0 ? -log10(-x) : NaN, x -> -exp10(-x);
    limits = (-10, -1), interval = (-Inf, 0), name = :negative_log10)

function _makie_axis_scale(ax::ChebAxes, dim::Symbol)
    getproperty(ax.props, Symbol(dim, :Scale)) == "log" || return identity
    coordinate = Symbol(dim, :Data)
    negative = false
    for h in ax.children
        h.Type in ("line", "animatedline") && h.Visible == "on" || continue
        h.LineStyle == "none" && h.Marker == "none" && continue
        for value in getproperty(h, coordinate)
            isfinite(value) || continue
            value > 0 && return log10
            negative |= value < 0
        end
    end
    return negative ? _MAKIE_NEGATIVE_LOG : log10
end

_makie_xy_scales(ax) = (_makie_axis_scale(ax, :X), _makie_axis_scale(ax, :Y))
_makie_in_scale(v, scale) =
    isfinite(v) && (scale === identity || (scale === _MAKIE_NEGATIVE_LOG ? v < 0 : v > 0))

function _makie_linecoords(ax, coords, scales)
    return ntuple(length(coords)) do i
        c = vec(coords[i])
        if i == 3
            return ax.props.ZScale == "log" ? log10.(_makie_positive(c)) : c
        end
        scale = scales[i]
        return scale === identity ? c : map(v -> _makie_in_scale(v, scale) ? v : NaN, c)
    end
end

function _makie_line!(out, h, coords, options)
    color = something(options.color, _makie_color(h.Color))
    if h.LineStyle != "none"
        push!(out, _makie_layer(Makie.lines!, coords...; color,
            linewidth = something(options.linewidth, 2h.LineWidth),
            linestyle = options.linestyle === nothing ? _MAKIE_LINESTYLES[h.LineStyle] : options.linestyle))
    end
    if h.Marker != "none"
        push!(out, _makie_marker(h, coords, color, options))
    end
    return out
end

function _makie_legend_line!(out, h, label, options)
    # Chebfun's dummy handles carry one column's line and marker styles.
    coords = ntuple(_ -> Float64[], isempty(h.ZData) ? 2 : 3)
    layers = _makie_line!(_MakieLayer[], h, coords, options)
    if length(layers) == 2
        line, marker = layers
        attrs = merge(line.attributes, (;
            markercolor = marker.attributes.color, marker.attributes.strokecolor,
            marker.attributes.strokewidth, marker.attributes.marker, marker.attributes.markersize))
        push!(out, _makie_layer(Makie.scatterlines!, coords...; label, attrs...))
    elseif !isempty(layers)
        push!(out, _makie_label(only(layers), label))
    end
    return out
end

function _makie_marker(h, coords, color, options)
    fc = h.MarkerFaceColor
    ec = h.MarkerEdgeColor
    face = fc isa AbstractVector ? _makie_color(fc) : fc == "none" && h.Marker != "." ? :transparent : color
    edge = ec isa AbstractVector ? _makie_color(ec) : ec == "none" ? :transparent : color
    return _makie_layer(Makie.scatter!, coords...; color = face, strokecolor = edge,
        strokewidth = h.Marker == "." ? 0 : 1,
        marker = something(options.marker, _MAKIE_MARKERS[h.Marker]),
        markersize = something(options.markersize, h.Marker == "." ? h.MarkerSize / 3 : h.MarkerSize / 1.5))
end

# A NaN-separated list of polygons, with one color per polygon.
function _makie_polygons(x, y)
    polygons = Vector{Makie.Point2d}[]
    start = 1
    for k in eachindex(x, y)
        isfinite(x[k]) && isfinite(y[k]) && continue
        k > start && push!(polygons, Makie.Point2d.(x[start:k-1], y[start:k-1]))
        start = k + 1
    end
    start <= length(x) && push!(polygons, Makie.Point2d.(x[start:end], y[start:end]))
    return polygons
end

function _makie_planefaces!(out, X, Y, C, palette, clim; levels = nothing, alpha = 1.0)
    xs, ys, values = _makie_gridfaces(X, Y, C, levels)
    isempty(values) && return out
    colors = [_makie_scaledcolor(palette, c, clim...) for c in values]
    push!(out, _makie_layer(Makie.poly!, _makie_polygons(xs, ys); color = colors,
        strokecolor = colors, strokewidth = 0.5, alpha))
    return out
end

function _makie_surface_colors(h, C, palette, override)
    override === nothing || return override
    h.FaceColor isa AbstractVector && return _makie_color(h.FaceColor)
    if _isrgbdata(C)
        scale = eltype(C) <: Union{UInt8,UInt16} ? typemax(eltype(C)) : 1
        return map(_makie_color, C[:, :, 1] ./ scale, C[:, :, 2] ./ scale, C[:, :, 3] ./ scale)
    end
    if getfield_default(h, :CDataMapping, "scaled") == "direct"
        return map(c -> isfinite(c) ? palette[floor(Int, clamp(c, 1, length(palette)))] :
                       Makie.RGBAf(0, 0, 0, 0), C)
    end
    return C
end

_makie_color(r, g, b) = all(isfinite, (r, g, b)) ? _makie_color([r, g, b]) : Makie.RGBAf(0, 0, 0, 0)

function _makie_surface!(out, h, ax, options)
    Z = _pmat(h.ZData)
    isempty(Z) && return out
    X, Y = _makie_gridcoordinates(h.XData, h.YData, size(Z)...)
    C = _isrgbdata(h.CData) ? h.CData : _pmat(h.CData)
    palette = _makie_palette(something(options.colormap, ax.props.Colormap))
    clim = _makie_clim(ax, options)
    getfield_default(h, :_Waterfall, false) &&
        return _makie_waterfall!(out, X, Y, Z, h, options, palette, clim)
    alpha = _makie_alpha(h.FaceAlpha)
    planar = _makie_planarsurface(h, ax)
    if h.FaceColor != "none" && !(h.FaceColor == [1, 1, 1] && h.EdgeColor == "flat" && alpha == 1)
        color = _makie_surface_colors(h, C, palette, options.color)
        if planar
            g = _makie_tensorgrid(h.XData, h.YData, Z)
            if g !== nothing && color isa AbstractMatrix{<:Real} && !any(isnan, color)
                x, y, rows, cols = g
                push!(out, _makie_layer(Makie.heatmap!, x, y, permutedims(color[rows, cols]);
                    colormap = palette, colorrange = clim, alpha))
            elseif color isa AbstractMatrix{<:Real}
                levels = length(palette) == 2 ? [-Inf, sum(clim) / 2] : nothing
                _makie_planefaces!(out, X, Y, color, palette, clim; levels, alpha)
            else
                _makie_flat_surface!(out, X, Y, Z, color; planar, alpha)
            end
        elseif h.FaceColor == "flat" || getfield_default(h, :_BallFunSurface, false) ||
               getfield_default(h, :_MeshFaceColors, false)
            # Flat faces and independent CData on the ball use one color per face.
            colors = color isa AbstractMatrix{<:Real} ?
                map(c -> _makie_scaledcolor(palette, c, clim...), color) : color
            _makie_flat_surface!(out, X, Y, Z, colors; planar, alpha,
                interpolate = h.FaceColor == "interp", samples = color isa AbstractMatrix{<:Real} ? color : nothing,
                palette, clim)
        else
            push!(out, _makie_layer(Makie.surface!, X, Y, Z; color,
                colormap = palette, colorrange = clim, alpha, shading = Makie.NoShading))
        end
    end
    if h.EdgeColor != "none" && h.LineStyle != "none" && h.EdgeAlpha != 0
        xs, ys, zs = _makie_meshlines(X, Y, Z)
        color = h.EdgeColor isa AbstractVector ? _makie_color(h.EdgeColor) : zs
        coords = planar ? (xs, ys) : (xs, ys, zs)
        push!(out, _makie_layer(Makie.lines!, coords...; color, colormap = palette,
            colorrange = clim, alpha = _makie_alpha(h.EdgeAlpha),
            linewidth = something(options.linewidth, 2h.LineWidth),
            linestyle = options.linestyle === nothing ? _MAKIE_LINESTYLES[h.LineStyle] : options.linestyle))
    end
    return out
end

# MATLAB waterfall closes each sampled row at the global minimum height.
# Batch the independent patches in one mesh and their outlines in one path.
function _makie_waterfall!(out, X, Y, Z, h, options, palette, clim)
    samples = filter(isfinite, Z)
    isempty(samples) && return out
    base, top = extrema(samples)
    basecolor = (base + top) / 2
    # Keep the original coordinates until Makie rescales them for rendering.
    vertices = Makie.Point3d[]
    faces = Makie.GeometryBasics.TriangleFace{Int}[]
    outline = Makie.Point3d[]
    edgecolors = Float64[]
    m, n = size(Z)
    for i in 1:m
        offset = length(vertices)
        for j in 1:n
            push!(vertices, Makie.Point3d(X[i, j], Y[i, j], Z[i, j]),
                            Makie.Point3d(X[i, j], Y[i, j], base))
        end
        for j in 1:n-1
            a = offset + 2j - 1
            all(p -> all(isfinite, p), view(vertices, a:a+3)) || continue
            push!(faces, (a, a+1, a+2), (a+1, a+3, a+2))
        end
        push!(outline, vertices[offset+2])
        append!(outline, view(vertices, offset+1:2:offset+2n-1))
        push!(outline, last(vertices), vertices[offset+2], Makie.Point3d(NaN, NaN, NaN))
        push!(edgecolors, basecolor)
        append!(edgecolors, view(Z, i, :))
        append!(edgecolors, (basecolor, basecolor, NaN))
    end
    push!(out, _makie_layer(Makie.mesh!, vertices, faces; color = _makie_color(h.FaceColor),
        shading = Makie.NoShading))
    push!(out, _makie_layer(Makie.lines!, outline; color = edgecolors, colormap = palette,
        colorrange = clim, linewidth = something(options.linewidth, 2h.LineWidth),
        linestyle = options.linestyle))
    return out
end

function _makie_flat_surface!(out, X, Y, Z, color; planar, alpha, interpolate = false,
                              samples = nothing, palette = nothing, clim = nothing)
    polygons = Vector{Makie.Point2d}[]
    vertices = Makie.Point3f[]
    triangles = Makie.GeometryBasics.TriangleFace{Int}[]
    colors = Makie.RGBAf[]
    m, n = size(Z)
    for j in 1:n-1, i in 1:m-1
        k = i + (j - 1) * m
        face = [k, k + m, k + m + 1, k + 1]
        all(v -> all(isfinite, (X[v], Y[v], Z[v])), face) || continue
        c = if samples !== nothing && interpolate
            _makie_scaledcolor(palette, sum(v -> samples[v], face) / 4, clim...)
        elseif color isa AbstractMatrix
            color[k]
        else
            Makie.to_color(color)
        end
        if planar
            push!(polygons, Makie.Point2d.(X[face], Y[face]))
            push!(colors, c)
        else
            k = length(vertices)
            append!(vertices, Makie.Point3f.(X[face], Y[face], Z[face]))
            push!(triangles, (k+1, k+2, k+3), (k+1, k+3, k+4))
            append!(colors, (c, c, c, c))
        end
    end
    isempty(colors) && return out
    if planar
        push!(out, _makie_layer(Makie.poly!, polygons; color = colors,
            strokecolor = colors, strokewidth = 0.5, alpha))
    else
        push!(out, _makie_layer(Makie.mesh!, vertices, triangles;
            color = colors, shading = Makie.NoShading, alpha))
    end
    return out
end

function _makie_clim(ax, options)
    lo, hi = something(options.colorrange, Tuple(get(ax, "CLim")))
    return isfinite(lo) && isfinite(hi) ? (lo, hi) : (0.0, 1.0)
end

function _makie_quiver!(out, h, ax, options)
    x, y, z, u, v, w = _quiver_scaled(h)
    isempty(x) && return out
    dim3 = !isempty(z)
    color = something(options.color, _makie_color(h.Color))
    if h.LineStyle != "none"
        head = h.ShowArrowHead in ("on", true) ? h.MaxHeadSize : 0.0
        coords = if getfield_default(h, :_BallFunQuiver, false)
            _ballfun_quiver_paths(x, y, z, u, v, w, head)
        elseif dim3
            _makie_quiverpaths(h, x, y, z, u, v, w)
        else
            _ballfun_quiver_paths(x, y, zeros(length(x)), u, v, zeros(length(x)), head)[1:2]
        end
        palette = _makie_palette(something(options.colormap, ax.props.Colormap))
        shaftcolor = options.color === nothing && isfield(h, :Magnitude) ?
            repeat(h.Magnitude; inner = head == 0 ? 3 : 7) : color
        push!(out, _makie_layer(Makie.lines!, coords...; color = shaftcolor,
            linewidth = something(options.linewidth, 2h.LineWidth),
            linestyle = _MAKIE_LINESTYLES[h.LineStyle], colormap = palette,
            colorrange = _makie_clim(ax, options)))
    end
    h.Marker == "none" || push!(out, _makie_marker(h, dim3 ? (x, y, z) : (x, y), color, options))
    return out
end

function _makie_contour!(out, h, ax, options)
    Z = _pmat(h.ZData)
    if getfield_default(h, :_FromSurfc, false)
        h = _mcontour!(ChebAxes(), "contour", h.XData, h.YData, Z)
    end
    isempty(h.LevelList) && return out
    X, Y = _makie_gridcoordinates(h.XData, h.YData, size(Z)...)
    size(X) == size(Y) == size(Z) || return out
    palette = _makie_palette(something(options.colormap, ax.props.Colormap))
    clim = _makie_clim(ax, options)
    dim3 = _makie_is3d(ax)
    base = dim3 ? get(ax, "ZLim")[1] : nothing
    if getfield_default(h, :Fill, "off") == "on"
        # Filled bands follow the grid geometry, including curvilinear grids.
        if base === nothing
            _makie_planefaces!(out, X, Y, Z, palette, clim; levels = h.LevelList)
        else
            xs, ys, cs = _makie_gridfaces(X, Y, Z, h.LevelList)
            polygons = _makie_polygons(xs, ys)
            points = Makie.Point3f[]
            faces = Makie.GeometryBasics.TriangleFace{Int}[]
            colors = Makie.RGBAf[]
            for (polygon, c) in zip(polygons, cs)
                start = length(points) + 1
                append!(points, (Makie.Point3f(p[1], p[2], base) for p in polygon))
                append!(faces, ((start, j, j+1) for j in start+1:length(points)-1))
                append!(colors, fill(_makie_scaledcolor(palette, c, clim...), length(polygon)))
            end
            isempty(faces) || push!(out, _makie_layer(Makie.mesh!, points, faces; color = colors,
                                                     shading = Makie.NoShading))
        end
    end
    (h.LineStyle == "none" || h.LineColor == "none") && return out
    C = _mcontour_matrix(h)
    x, y, z, values = Float64[], Float64[], Float64[], Float64[]
    midpoints, labels = Int[], String[]
    showText = getfield_default(h, :ShowText, "off") == "on"
    k = 1
    while k <= size(C, 2)
        level, count = C[:, k]
        idx = k+1:k+Int(count)
        if showText
            push!(midpoints, length(x) + cld(length(idx), 2))
            push!(labels, @sprintf("%g", level))
        end
        append!(x, view(C, 1, idx))
        append!(y, view(C, 2, idx))
        append!(values, fill(level, length(idx)))
        if dim3
            append!(z, fill(h.ZLocation == "data" ? level : base, length(idx)))
            push!(z, NaN)
        end
        push!(x, NaN); push!(y, NaN); push!(values, NaN)
        k = last(idx) + 1
    end
    isempty(x) && return out
    color = options.color === nothing ?
        (h.LineColor isa AbstractVector ? _makie_color(h.LineColor) : values) : options.color
    coords = dim3 ? (x, y, z) : (x, y)
    push!(out, _makie_layer(Makie.lines!, coords...; color, colormap = palette, colorrange = clim,
        linewidth = something(options.linewidth, 2h.LineWidth), linestyle = _MAKIE_LINESTYLES[h.LineStyle]))
    isempty(labels) || push!(out, _makie_layer(Makie.text!,
        map(c -> c[midpoints], coords)...; text = labels, align = (:center, :center)))
    return out
end

function _makie_layers(h::MStruct, ax::ChebAxes, options = _makie_options(),
                       scales = _makie_xy_scales(ax))
    out = _MakieLayer[]
    h.Visible == "off" && return out
    t = h.Type
    if t in ("line", "animatedline")
        any(isfinite, h.XData) || return out
        coords = isempty(h.ZData) ? (h.XData, h.YData) : (h.XData, h.YData, h.ZData)
        _makie_line!(out, h, _makie_linecoords(ax, coords, scales), options)
    elseif t == "surface"
        _makie_surface!(out, h, ax, options)
    elseif t == "contour"
        _makie_contour!(out, h, ax, options)
    elseif t == "quiver"
        _makie_quiver!(out, h, ax, options)
    elseif t == "patch"
        polys = _makie_polygons(vec(h.XData), vec(h.YData))
        color = h.FaceColor == "none" ? :transparent : _makie_color(h.FaceColor)
        edge = h.EdgeColor == "none" ? :transparent : _makie_color(h.EdgeColor)
        isempty(polys) || push!(out, _makie_layer(Makie.poly!, polys; color,
            strokecolor = edge, strokewidth = 2h.LineWidth, alpha = _makie_alpha(h.FaceAlpha)))
    elseif t == "text"
        ha = Symbol(h.HorizontalAlignment)
        va = h.VerticalAlignment in ("top", "bottom") ? Symbol(h.VerticalAlignment) : :center
        push!(out, _makie_layer(Makie.text!, (_makie_is3d(ax) ? Makie.Point3f(h.Position) : Makie.Point2f(h.Position[1:2]));
            text = h.String, fontsize = h.FontSize, align = (ha, va),
            rotation = deg2rad(h.Rotation), color = _makie_color(h.Color)))
    elseif t == "arrowshape"
        x, y, u, v = h.Position
        push!(out, _makie_layer(Makie.arrows2d!, [Makie.Point2f(x, y)], [Makie.Vec2f(u, v)];
            color = _makie_color(h.Color), shaftwidth = 2h.LineWidth,
            tiplength = h.HeadLength, tipwidth = h.HeadWidth))
    elseif t == "rectangle"
        x, y, w, z = h.Position
        push!(out, _makie_layer(Makie.lines!, [x, x+w, x+w, x, x], [y, y, y+z, y+z, y];
            color = _makie_color(h.EdgeColor), linewidth = 2h.LineWidth))
    elseif t == "stem"
        x, y, z = vec(h.XData), vec(h.YData), vec(h.ZData)
        base = ax.props.ZScale == "log" ? minimum(filter(>(0), z); init = 1.0) : h.BaseValue
        sep = fill(NaN, length(x))
        coords = map(a -> vec(permutedims(hcat(a..., sep))), ((x, x), (y, y), (fill(base, length(z)), z)))
        push!(out, _makie_layer(Makie.lines!, _makie_linecoords(ax, coords, scales)...; color = _makie_color(h.Color)))
        push!(out, _makie_marker(h, _makie_linecoords(ax, (x, y, z), scales), _makie_color(h.Color), options))
    elseif t == "scatter"
        push!(out, _makie_layer(Makie.scatter!, vec(h.XData), vec(h.YData), vec(h.ZData);
            color = vec(h.CData), colormap = _makie_palette(something(options.colormap, ax.props.Colormap)),
            colorrange = _makie_clim(ax, options), markersize = sqrt(h.SizeData) / 1.5))
    elseif t == "isosurface"
        _makie_isosurface!(out, h, ax, options)
    end
    return out
end

_makie_options(; color = nothing, colormap = nothing, colorrange = nothing, linewidth = nothing,
               linestyle = nothing, marker = nothing, markersize = nothing) =
    (; color, colormap, colorrange, linewidth, linestyle, marker, markersize)

_makie_is3d(ax::ChebAxes) = any(h -> h.Visible == "on" && _is3d(h) && !_makie_planarsurface(h, ax), ax.children)

function _makie_alllayers(ax, options = _makie_options(), label = nothing)
    out = _MakieLayer[]
    seen = Set{Int}()
    labels = ax.props.Legend
    scales = _makie_xy_scales(ax)
    for h in ax.children
        layers = _makie_layers(h, ax, options, scales)
        displayname = nothing
        if getfield_default(h, :HandleVisibility, "on") == "on"
            name = getfield_default(h, :DisplayName, "")
            displayname = !isempty(name) ? name : h.Type == "line" ? label : nothing
        end
        if isempty(layers)
            if displayname !== nothing && h.Type == "line"
                _makie_legend_line!(out, h, displayname, options)
            end
            continue
        end
        index = getfield_default(h, :_ColorIndex, 0)
        if labels !== nothing && 0 < index <= length(labels) && !(index in seen)
            displayname = labels[index]
            push!(seen, index)
        end
        displayname === nothing || (layers[1] = _makie_label(first(layers), displayname))
        append!(out, layers)
    end
    return out
end

# Split each grid cell into six tetrahedra about a shared diagonal. Linear
# interpolation on their crossed edges gives a mesh CairoMakie can draw.
function _makie_isosurface!(out, h, ax, options)
    X, Y, Z, V = h.XData, h.YData, h.ZData, h.VData
    level = h.IsoValue
    points = Makie.Point3f[]
    faces = Makie.GeometryBasics.TriangleFace{Int}[]
    offsets = (CartesianIndex(0,0,0), CartesianIndex(1,0,0), CartesianIndex(1,1,0),
               CartesianIndex(0,1,0), CartesianIndex(0,0,1), CartesianIndex(1,0,1),
               CartesianIndex(1,1,1), CartesianIndex(0,1,1))
    tetrahedra = ((1,2,3,7), (1,3,4,7), (1,4,8,7), (1,8,5,7), (1,5,6,7), (1,6,2,7))
    for cell in CartesianIndices(size(V) .- 1)
        corners = map(d -> cell + d, offsets)
        values = map(i -> V[i], corners)
        all(isfinite, values) && minimum(values) < level <= maximum(values) || continue
        for tetra in tetrahedra
            above = filter(i -> values[i] >= level, tetra)
            below = filter(i -> values[i] < level, tetra)
            (isempty(above) || isempty(below)) && continue
            interpolate(a, b) = begin
                t = (level - values[a]) / (values[b] - values[a])
                i, j = corners[a], corners[b]
                Makie.Point3f((1-t)*X[i] + t*X[j], (1-t)*Y[i] + t*Y[j], (1-t)*Z[i] + t*Z[j])
            end
            start = length(points)
            if length(above) == length(below)
                a, b = above
                c, d = below
                append!(points, (interpolate(a,c), interpolate(a,d), interpolate(b,d), interpolate(b,c)))
                push!(faces, (start+1, start+2, start+3), (start+1, start+3, start+4))
            else
                tip, rest = length(above) == 1 ? (only(above), below) : (only(below), above)
                append!(points, map(i -> interpolate(tip, i), rest))
                push!(faces, (start+1, start+2, start+3))
            end
        end
    end
    if !isempty(faces)
        palette = _makie_palette(something(options.colormap, ax.props.Colormap))
        color = something(options.color, _makie_scaledcolor(palette, level, extrema(V)...))
        push!(out, _makie_layer(Makie.mesh!, points, faces; color, shading = Makie.NoShading))
    end
    return out
end
