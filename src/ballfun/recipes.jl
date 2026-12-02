# BallFun surfaces carry sampled CData independently of their geometry. GR's
# polygon mesh accepts an explicit color per face, unlike its height shading.

function _ballfun_color_limits(ax, attrs)
    clims = get(attrs, :clims, nothing)
    clims isa Tuple{Real,Real} && all(isfinite, clims) && return clims
    ax.props.CLimMode == "manual" && return Tuple(ax.props.CLim)
    lo, hi = Inf, -Inf
    for h in ax.children
        h.Type == "surface" && h.Visible == "on" && h.FaceColor in ("interp", "flat") || continue
        for c in h.CData
            isfinite(c) || continue
            lo, hi = min(lo, c), max(hi, c)
        end
    end
    return lo, hi
end

function _ballfun_surface_series(h, ax, attrs, colors)
    out = Tuple{Dict{Symbol,Any},Dict{Symbol,Any},Tuple}[]
    h.Visible == "off" && return out
    fcol = h.FaceColor
    if fcol != "none"
        m, n = size(h.ZData)
        coords = (vec(h.XData), vec(h.YData), vec(h.ZData))
        C = vec(h.CData)
        valid = isfinite.(coords[1]) .& isfinite.(coords[2]) .& isfinite.(coords[3])
        fcol isa AbstractVector || (valid .&= isfinite.(C))
        faces = NTuple{4,Int}[]
        samples = Float64[]
        for col in 1:n-1, row in 1:m-1
            i = row + (col - 1) * m
            corners = (i, i + 1, i + m + 1, i + m)
            all(j -> valid[j], corners) || continue
            push!(faces, corners)
            push!(samples, fcol == "flat" ? C[i] : sum(j -> C[j], corners) / 4)
        end
        if !isempty(faces)
            facecolors = if fcol isa AbstractVector
                fill(_plots_color(fcol), length(faces))
            else
                cmap = get(attrs, :seriescolor, :auto)
                cmap === :auto && (cmap = _plots_cmap(ax.props.Colormap))
                color = cmap === nothing ? colors.cgrad() : colors.plot_color(cmap)
                if color isa colors.Colorant
                    fill(color, length(faces))
                else
                    grad = color isa colors.ColorGradient ? color : colors.cgrad(color)
                    lo, hi = _ballfun_color_limits(ax, attrs)
                    [grad[hi > lo ? clamp((c - lo) / (hi - lo), 0, 1) : 0.5] for c in samples]
                end
            end
            d = Dict{Symbol,Any}(:fillcolor => facecolors, :colorbar => false)
            h.FaceAlpha isa Real && (d[:fillalpha] = h.FaceAlpha)
            # GR resolves a border color even when the border is invisible.
            f = Dict{Symbol,Any}(:seriestype => :mesh3d, :connections => faces,
                                 :linecolor => :black, :linewidth => 0)
            coords = all(valid) ? coords : map(v -> ifelse.(valid, v, 0.0), coords)
            push!(out, (d, f, coords))
        end
    end
    if h.EdgeColor != "none"
        edges = copy(h)
        edges.FaceColor = "none"
        append!(out, _plots_series(edges, ax))
    end
    return out
end

# quiver3 uses sqrt(N) to compute the spacing for a list of N sample points.
function _ballfun_quiver_scaled(h)
    x, y, z = vec(h.XData), vec(h.YData), vec(h.ZData)
    u, v, w = vec(h.UData), vec(h.VData), vec(h.WData)
    if h.AutoScale in ("on", true) && !isempty(u)
        n = msqrt(length(x))
        dx = (maximum(x) - minimum(x)) / n
        dy = (maximum(y) - minimum(y)) / n
        dz = (maximum(z) - minimum(z)) / n
        step = msqrt(dx^2 + dy^2 + dz^2)
        longest = maximum(filter(isfinite, msqrt.(u .^ 2 .+ v .^ 2 .+ w .^ 2)); init = 0.0)
        if step > 0 && longest > 0
            s = h.AutoScaleFactor * (step / longest)
            u, v, w = u .* s, v .* s, w .* s
        end
    end
    return x, y, z, u, v, w
end

# GR draws a 3D head as two line segments meeting at the scaled shaft tip.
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

function _ballfun_quiver_series(h, ax, attrs = nothing, colors = nothing)
    out = Tuple{Dict{Symbol,Any},Dict{Symbol,Any},Tuple}[]
    h.Visible == "off" && return out
    x, y, z, u, v, w = _ballfun_quiver_scaled(h)
    d = Dict{Symbol,Any}(:linewidth => 2 * h.LineWidth)
    h._ColorIndex == 0 && (d[:seriescolor] = _plots_color(h.Color))
    if h.LineStyle != "none"
        tail = copy(d)
        headsize = h.ShowArrowHead in ("on", true) ? h.MaxHeadSize : 0.0
        tail[:linestyle] = _PLOTS_LINESTYLES[h.LineStyle]
        if isfield(h, :Magnitude)
            cmap = _plots_cmap(ax.props.Colormap)
            cmap === nothing || (tail[:linecolor] = cmap)
            tail[:line_z] = repeat(h.Magnitude; inner = headsize == 0 ? 3 : 7)
            ax.props.CLim[2] > ax.props.CLim[1] && (tail[:clims] = Tuple(ax.props.CLim))
        end
        path = _ballfun_quiver_paths(x, y, z, u, v, w, headsize)
        push!(out, (tail, Dict{Symbol,Any}(:seriestype => :path3d), path))
    end
    if h.Marker != "none"
        d[:markershape] = _PLOTS_MARKERS[h.Marker]
        d[:markersize] = h.MarkerSize / 1.5
        push!(out, (d, Dict{Symbol,Any}(:seriestype => :scatter3d), (x, y, z)))
    end
    return out
end
