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

import PlotUtils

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
    cm == "parula" && return nothing
    return Symbol(cm)
end

_plots_gradient(cmap) = cmap === nothing ? PlotUtils.cgrad() : PlotUtils.cgrad(cmap)

function _plots_clims(ax::ChebAxes, clims)
    clims isa Tuple{Real,Real} && all(isfinite, clims) && return clims
    ax.props.CLimMode == "manual" && return Tuple(ax.props.CLim)
    lo, hi = Inf, -Inf
    for h in ax.children
        h.Type == "surface" && h.Visible == "on" && h.FaceColor != "none" || continue
        for c in h.CData
            isfinite(c) || continue
            lo = min(lo, c)
            hi = max(hi, c)
        end
    end
    return lo, hi
end

# GR's parametric surface renderer shades by height. The polygon mesh renderer
# takes an explicit color for each face, independent of the vertex coordinates.
function _plots_surface_mesh(X, Y, Z, C, fcol, cmap, clims)
    m, n = size(Z)
    x = _misvector(X) ? repeat(vec(X); inner = m) : vec(X)
    y = _misvector(Y) ? repeat(vec(Y); outer = n) : vec(Y)
    z, colors = vec(Z), vec(C)
    valid = isfinite.(x) .& isfinite.(y) .& isfinite.(z)
    fcol isa AbstractVector || (valid .&= isfinite.(colors))
    faces = NTuple{4,Int}[]
    samples = Float64[]
    for col in 1:n-1, row in 1:m-1
        i = row + (col - 1) * m
        corners = (i, i + 1, i + m + 1, i + m)
        all(j -> valid[j], corners) || continue
        push!(faces, corners)
        push!(samples, fcol == "flat" ? colors[i] : sum(j -> colors[j], corners) / 4)
    end
    isempty(faces) && return nothing
    facecolors = if fcol isa AbstractVector
        fill(_plots_color(fcol), length(faces))
    else
        grad = _plots_gradient(cmap)
        lo, hi = clims
        [grad[hi > lo ? clamp((c - lo) / (hi - lo), 0, 1) : 0.5] for c in samples]
    end
    # Invalid vertices are unused. GR still receives the full vertex arrays.
    coords = all(valid) ? (x, y, z) : map(v -> ifelse.(valid, v, 0.0), (x, y, z))
    return faces, facecolors, coords
end

# Is a MATLAB surface on a tensor grid (vectors x, y with X[i, j] = x[j],
# Y[i, j] = y[i])?  Returns (x, y, rows, cols) with NaN rows/columns removed,
# or nothing.
function _plots_tensorgrid(X, Y, Z)
    Z = _pmat(Z)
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

# Grid lines of a MATLAB mesh (rows and columns of X, Y, Z) as one NaN-separated
# path.
function _plots_meshlines(X, Y, Z)
    Z = _pmat(Z)
    m, n = size(Z)
    Xm = _misvector(X) ? repeat(reshape(vec(X), 1, :), m, 1) : X
    Ym = _misvector(Y) ? repeat(vec(Y), 1, n) : Y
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

_is3d(h::MStruct) = h.Type in ("surface", "stem", "scatter", "isosurface") ||
                    (h.Type == "contour" ? h.ZLocation == "data" :
                     (isfield(h, :ZData) && !isempty(h.ZData)))

# A shaft and an open head per vector. GR does not draw the Plots `arrow`
# attribute on 3D paths, so both use data coordinates and share the same tip.
function _plots_quiver3_paths(x, y, z, u, v, w, headsize)
    tips = (x + u, y + v, z + w)
    sep = fill(NaN, length(x))
    if headsize == 0
        return map((base, tip) -> vec(permutedims(hcat(base, tip, sep))), (x, y, z), tips)
    end

    # Offset the two sides of the head perpendicular to the shaft.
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

# The Plots series of one graphics object: a vector of
# (defaults, forced attributes, data args) triples.
function _plots_series(h::MStruct, ax::ChebAxes; clims = _plots_clims(ax, nothing))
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
        C = _pmat(h.CData)
        fcol = h.FaceColor
        cmap = _plots_cmap(ax.props.Colormap)
        if fcol != "none" && !(fcol isa AbstractVector && h.EdgeColor == "flat" && fcol == [1, 1, 1] &&
                               h.FaceAlpha == 1)
            # Faces:
            g = _plots_tensorgrid(X, Y, Z)
            d = Dict{Symbol,Any}(); f = Dict{Symbol,Any}()
            if ax.props.View == [0.0, 90.0] && g !== nothing
                # Seen from above: a heatmap of the colour data.
                x, y, rows, cols = g
                f[:seriestype] = :heatmap
                cmap === nothing || (d[:seriescolor] = cmap)
                ax.props.CLimMode == "manual" && (d[:clims] = Tuple(ax.props.CLim))
                h.FaceAlpha isa Real && (d[:fillalpha] = h.FaceAlpha)
                push!(out, (d, f, (x, y, C[rows, cols])))
            elseif g !== nothing && (fcol isa AbstractVector || isequal(C, Z))
                x, y, rows, cols = g
                f[:seriestype] = :surface
                if fcol isa AbstractVector
                    c = _plots_color(fcol)
                    d[:seriescolor] = [c, c]
                else
                    cmap === nothing || (d[:seriescolor] = cmap)
                end
                h.FaceAlpha isa Real && (d[:fillalpha] = h.FaceAlpha)
                d[:colorbar] = false
                push!(out, (d, f, (x, y, Z[rows, cols])))
            elseif g !== nothing || size(X) == size(Y) == size(Z)
                mesh = _plots_surface_mesh(X, Y, Z, C, fcol, cmap, clims)
                if mesh !== nothing
                    f[:seriestype] = :mesh3d
                    f[:connections], d[:fillcolor], coords = mesh
                    d[:linewidth] = 0
                    d[:colorbar] = false
                    h.FaceAlpha isa Real && (d[:fillalpha] = h.FaceAlpha)
                    push!(out, (d, f, coords))
                end
            end
        end
        if h.EdgeColor != "none" && !(h.EdgeAlpha isa Real && h.EdgeAlpha == 0)
            # Edges (MATLAB mesh lines):
            xs, ys, zs = _plots_meshlines(X, Y, Z)
            d = Dict{Symbol,Any}(); f = Dict{Symbol,Any}(:seriestype => :path3d)
            if h.EdgeColor isa AbstractVector
                d[:seriescolor] = _plots_color(h.EdgeColor)
            else
                d[:line_z] = zs
                cmap === nothing || (d[:seriescolor] = cmap)
            end
            d[:linewidth] = 2 * h.LineWidth
            h.EdgeAlpha isa Real && (d[:linealpha] = h.EdgeAlpha)
            d[:colorbar] = false
            push!(out, (d, f, (xs, ys, zs)))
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
        d = Dict{Symbol,Any}(); f = Dict{Symbol,Any}()
        if !(isfield(h, :_ColorIndex) && h._ColorIndex > 0)
            d[:seriescolor] = _plots_color(h.Color)
        end
        d[:linewidth] = 2 * h.LineWidth
        if isempty(z)
            f[:seriestype] = :quiver
            f[:quiver] = (u, v)
            push!(out, (d, f, (x, y)))
        else
            colored = isfield(h, :Magnitude)
            if colored
                ax.props.CLim[2] > ax.props.CLim[1] && (d[:clims] = Tuple(ax.props.CLim))
            end
            cmap = colored ? _plots_gradient(_plots_cmap(ax.props.Colormap)) : nothing
            if h.LineStyle != "none"
                tail = copy(d)
                headsize = h.ShowArrowHead == "on" ? h.MaxHeadSize : 0.0
                path = _plots_quiver3_paths(x, y, z, u, v, w, headsize)
                tail[:linestyle] = _PLOTS_LINESTYLES[h.LineStyle]
                if colored
                    tail[:linecolor] = cmap
                    tail[:line_z] = repeat(h.Magnitude; inner = headsize == 0 ? 3 : 7)
                end
                push!(out, (tail, Dict{Symbol,Any}(:seriestype => :path3d), path))
            end
            if h.Marker != "none"
                d[:markershape] = _PLOTS_MARKERS[h.Marker]
                d[:markersize] = h.MarkerSize / 1.5
                if colored
                    d[:markercolor] = cmap
                    d[:marker_z] = h.Magnitude
                end
                f[:seriestype] = :scatter3d
                push!(out, (d, f, (x, y, z)))
            end
        end
    elseif t == "contour" && !(h.ZLocation == "zmin" && any(c -> c.Type == "surface", ax.children))
        # (The contours of SURFC, drawn beneath the surface, are not drawn.)
        h.Visible == "off" && return out
        g = _plots_tensorgrid(h.XData, h.YData, h.ZData)
        g === nothing && return out
        x, y, rows, cols = g
        d = Dict{Symbol,Any}(); f = Dict{Symbol,Any}()
        f[:seriestype] = h.ZLocation == "data" ? :contour3d : :contour
        isempty(h.LevelList) || (d[:levels] = h.LevelList)
        isfield(h, :Fill) && h.Fill == "on" && (d[:fill] = true)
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

# All series of a ChebAxes, ordered so that each colour group starts with its
# primary series: a vector of (defaults, forced, args) triples.
function _plots_allseries(ax::ChebAxes, clims = nothing)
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
    clims = _plots_clims(ax, clims)
    nprim = 0
    for (h, primary) in order
        ss = _plots_series(h, ax; clims)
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
    is3d = any(_is3d, ax.children)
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
    if is3d && p.View != [0.0, 90.0]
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

    for (d, f, args) in _plots_allseries(ax, get(plotattributes, :clims, nothing))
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
