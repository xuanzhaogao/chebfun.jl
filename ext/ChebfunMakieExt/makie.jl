# A composite recipe keeps the separate lines, markers, fills and surfaces
# of a MATLAB axes on the same Makie axis.

Makie.@recipe _ChebfunPlot (graphics,) begin
    color = nothing
    colormap = nothing
    colorrange = nothing
    linewidth = nothing
    linestyle = nothing
    marker = nothing
    markersize = nothing
    label = nothing
end

const _MakieChebCurve = Union{AbstractChebfun, OneFun, Fun, ADChebfun, AbstractChebMatrix}
const _MakieChebSurface = Union{SeparableApprox, ChebFun2v, BallFun}
const _MakieChebVector = Union{ChebFun2v, ChebFun3v, SphereFunv, DiskFunv, BallFunv}
const _MakieChebInput = Union{_MakieChebCurve, _MakieChebSurface, _MakieChebVector,
                              ChebAxes, ChebFun3, TreeVar, TreeVarPlot}

Makie.plottype(::_MakieChebInput, args...) = _ChebfunPlot

Makie.convert_arguments(::Type{<:_ChebfunPlot}, ax::ChebAxes) = (ax,)
Makie.convert_arguments(::Type{<:_ChebfunPlot}, f::_MakieChebCurve, args...) =
    (plot(ChebAxes(), f, args...),)
Makie.convert_arguments(::Type{<:_ChebfunPlot}, f::Union{SeparableApprox, BallFun, ChebFun3}, args...) =
    (plot(ChebAxes(), f, args...),)
Makie.convert_arguments(::Type{<:_ChebfunPlot}, f::_MakieChebVector, args...) =
    ((f isa ChebFun3v ? quiver3 : quiver)(ChebAxes(), f, args...),)

function Makie.convert_arguments(P::Type{<:Makie.Lines}, f::Union{AbstractChebfun, OneFun, Fun})
    ax = plot(ChebAxes(), f)
    x, y = Float64[], Float64[]
    for h in ax.children
        h.Type == "line" && h.Visible == "on" && h.LineStyle != "none" || continue
        isempty(h.XData) && continue
        append!(x, h.XData); append!(y, h.YData)
        push!(x, NaN); push!(y, NaN)
    end
    return Makie.convert_arguments(P, x, y)
end

function _makie_surface_data(f)
    ax = surf(ChebAxes(), f)
    return filter(h -> h.Type == "surface" && h.Visible == "on" && !isempty(h.ZData), ax.children)
end

function Makie.convert_arguments(P::Type{<:Makie.Surface}, f::ChebFun2)
    hs = _makie_surface_data(f)
    isempty(hs) && return Makie.convert_arguments(P, Float64[], Float64[], zeros(0, 0))
    length(hs) == 1 || throw(ArgumentError("Use Makie.plot or Chebfun.surf for multiple surfaces."))
    h = only(hs)
    Z = _pmat(h.ZData)
    X, Y = _makie_gridcoordinates(h.XData, h.YData, size(Z)...)
    return Makie.convert_arguments(P, X, Y, Z)
end

# These surface calls need the independent CData or several surface children.
# The composite recipe can carry both the sampled geometry and its colors.
const _MakieMappedSurface = Union{SphereFun, DiskFun, BallFun, ChebFun2v, ChebFun3}

const _MakiePlotPosition = Union{Makie.Figure, Makie.GridPosition, Makie.GridSubposition}
const _MakiePlotAxis = Union{Makie.Axis, Makie.Axis3, Makie.LScene, Makie.Scene}

_makie_record_surface(f::_MakieMappedSurface, args...) =
    (f isa ChebFun3 ? slice : surf)(ChebAxes(), f, args...)

Makie.surface(f::_MakieMappedSurface, args...; kwargs...) =
    _makie_render(_makie_record_surface(f, args...); kwargs...)
Makie.surface(position::_MakiePlotPosition, f::_MakieMappedSurface, args...; kwargs...) =
    Makie.plot(position, _makie_record_surface(f, args...); kwargs...)
Makie.surface!(axis::_MakiePlotAxis, f::_MakieMappedSurface, args...; kwargs...) =
    Makie.plot!(axis, _makie_record_surface(f, args...); kwargs...)
Makie.surface!(f::_MakieMappedSurface, args...; kwargs...) =
    Makie.plot!(_makie_record_surface(f, args...); kwargs...)

function Makie.convert_arguments(P::Type{<:Makie.Contour}, f::ChebFun2)
    # Makie's contour recipes need finite data to select their default levels.
    isempty(f) && return (Makie.PlotSpec[],)
    d = contourData(f)
    Z = _pmat(d.z)
    X, Y = _makie_gridcoordinates(d.x, d.y, size(Z)...)
    return Makie.convert_arguments(P, X, Y, Z)
end

const _MakieMappedContour = Union{SphereFun, DiskFun}

function _makie_record_contour(command, f, args, levels)
    positional = levels === nothing ? () :
        levels isa AbstractVector && length(levels) == 1 ? (repeat(levels, 2),) : (levels,)
    return command(ChebAxes(), f, positional..., args...)
end

for (command, bang) in ((:contour, :contour!), (:contourf, :contourf!))
    @eval begin
        Makie.$command(f::_MakieMappedContour, args...; levels = nothing, kwargs...) =
            _makie_render(_makie_record_contour($command, f, args, levels); kwargs...)
        Makie.$command(position::_MakiePlotPosition, f::_MakieMappedContour, args...; levels = nothing, kwargs...) =
            Makie.plot(position, _makie_record_contour($command, f, args, levels); kwargs...)
        Makie.$bang(axis::_MakiePlotAxis, f::_MakieMappedContour, args...; levels = nothing, kwargs...) =
            Makie.plot!(axis, _makie_record_contour($command, f, args, levels); kwargs...)
        Makie.$bang(f::_MakieMappedContour, args...; levels = nothing, kwargs...) =
            Makie.plot!(_makie_record_contour($command, f, args, levels); kwargs...)
    end
end

function Makie.convert_arguments(P::Type{<:Makie.Contourf}, f::ChebFun2)
    isempty(f) && return (Makie.PlotSpec[],)
    d = contourData(f)
    Z = _pmat(d.z)
    x, y, rows, cols = _makie_tensorgrid(d.x, d.y, Z)
    return Makie.convert_arguments(P, x, y, permutedims(Z[rows, cols]))
end

function Makie.convert_arguments(P::Type{<:Makie.Arrows2D}, f::Union{ChebFun2v, DiskFunv})
    isempty(f) && return Makie.convert_arguments(P, Makie.Point2f[], Makie.Vec2f[])
    ax = quiver(ChebAxes(), f)
    x, y, _, u, v, _ = _quiver_scaled(only(ax.output))
    return Makie.convert_arguments(P, x, y, u, v)
end

function Makie.convert_arguments(P::Type{<:Makie.Arrows3D}, f::Union{ChebFun2v, ChebFun3v, SphereFunv, BallFunv})
    isempty(f) && return Makie.convert_arguments(P, Makie.Point3f[], Makie.Vec3f[])
    ax = quiver3(ChebAxes(), f)
    x, y, z, u, v, w = _quiver_scaled(only(ax.output))
    return Makie.convert_arguments(P, x, y, z, u, v, w)
end

function Makie.convert_arguments(::Type{<:_ChebfunPlot}, p::_TreeVarPlot)
    ax = ChebAxes()
    hold(ax, true)
    for (a, b) in p.edges
        _mplot!(ax, p.x[[a, b]], p.y[[a, b]], "b-")
    end
    _mplot!(ax, p.x, p.y, "o", "MarkerFaceColor", "b")
    for (x, y, label) in zip(p.x, p.y, p.labels)
        _mtext!(ax, x, y, label, "HorizontalAlignment", "center")
    end
    _axset!(ax, "XLim", [0, 1], "YLim", [0, 1], "Visible", "off")
    _mtitle!(ax, "Function evaluation tree")
    return (ax,)
end

Makie.convert_arguments(P::Type{<:_ChebfunPlot}, t::TreeVar) =
    Makie.convert_arguments(P, treeVar_plotTree(t.tree))

Makie.preferred_axis_type(p::_ChebfunPlot) = _makie_is3d(p[1][]) ? Makie.Axis3 : Makie.Axis

function _makie_limit(p, dim, scale = getproperty(p, Symbol(dim, "Scale")) == "log" ? log10 : identity)
    getproperty(p, Symbol(dim, "LimMode")) == "manual" || return (nothing, nothing)
    return map(Tuple(getproperty(p, Symbol(dim, "Lim")))) do value
        _makie_in_scale(value, scale) ? value : nothing
    end
end

function _makie_negative_logticks(lo, hi)
    ticks, _ = Makie.get_ticks(Makie.automatic, log10, Makie.automatic, -hi, -lo)
    return -reverse(ticks)
end

function _makie_axis_attrs(p)
    attrs = (; title = p.Title, xlabel = p.XLabel, ylabel = p.YLabel,
             xgridvisible = p.XGrid == "on", ygridvisible = p.YGrid == "on",
             xreversed = p.XDir == "reverse", yreversed = p.YDir == "reverse")
    return isfield(p, :TitleFontSize) ? merge(attrs, (; titlesize = p.TitleFontSize)) : attrs
end

function Makie.preferred_axis_attributes(::Type{Makie.Axis}, plot::_ChebfunPlot)
    ax = plot[1][]
    p = ax.props
    xscale, yscale = _makie_xy_scales(ax)
    attrs = merge(_makie_axis_attrs(p), (;
        limits = (_makie_limit(p, :X, xscale), _makie_limit(p, :Y, yscale)),
        xscale, yscale))
    xticks = p.XTick === nothing && xscale === _MAKIE_NEGATIVE_LOG ? _makie_negative_logticks : p.XTick
    yticks = p.YTick === nothing && yscale === _MAKIE_NEGATIVE_LOG ? _makie_negative_logticks : p.YTick
    xticks === nothing || (attrs = merge(attrs, (; xticks)))
    yticks === nothing || (attrs = merge(attrs, (; yticks)))
    if p.DataAspectRatioMode == "manual" && p.DataAspectRatio[1] == p.DataAspectRatio[2]
        attrs = merge(attrs, (; aspect = Makie.DataAspect()))
    elseif p.PlotBoxAspectRatioMode == "manual"
        attrs = merge(attrs, (; aspect = Makie.AxisAspect(p.PlotBoxAspectRatio[1] / p.PlotBoxAspectRatio[2])))
    end
    if p.Visible == "off"
        attrs = merge(attrs, (; xgridvisible = false, ygridvisible = false,
            xticksvisible = false, yticksvisible = false, xticklabelsvisible = false,
            yticklabelsvisible = false, xlabelvisible = false, ylabelvisible = false,
            leftspinevisible = false, rightspinevisible = false,
            topspinevisible = false, bottomspinevisible = false))
    end
    return attrs
end

function Makie.preferred_axis_attributes(::Type{Makie.Axis3}, plot::_ChebfunPlot)
    p = plot[1][].props
    zlim = _makie_limit(p, :Z)
    attrs = merge(_makie_axis_attrs(p), (;
        limits = (_makie_limit(p, :X), _makie_limit(p, :Y), zlim),
        zlabel = p.ZLabel, zgridvisible = p.ZGrid == "on", zreversed = p.ZDir == "reverse",
        azimuth = deg2rad(p.View[1] + 90), elevation = deg2rad(p.View[2])))
    if p.DataAspectRatioMode == "manual"
        attrs = merge(attrs, (; aspect = :data))
    elseif p.PlotBoxAspectRatioMode == "manual"
        attrs = merge(attrs, (; aspect = Tuple(p.PlotBoxAspectRatio)))
    end
    if p.ZScale == "log"
        zlim = map(z -> z === nothing ? nothing : z > 0 ? log10(z) : nothing, zlim)
        attrs = merge(attrs, (; limits = (_makie_limit(p, :X), _makie_limit(p, :Y), zlim),
            ztickformat = ticks -> [@sprintf("%.3g", 10.0^z) for z in ticks]))
    end
    if p.Visible == "off"
        for d in (:x, :y, :z), part in (:grid, :ticks, :ticklabels, :label, :spines, :panel)
            attrs = merge(attrs, NamedTuple{(Symbol(d, part, :visible),)}((false,)))
        end
    end
    return attrs
end

function Makie.plot!(p::_ChebfunPlot)
    inputs = [:graphics, :color, :colormap, :colorrange, :linewidth, :linestyle,
              :marker, :markersize, :label]
    Makie.map!(p, inputs, :layerspecs) do ax, color, colormap, colorrange, linewidth,
                                           linestyle, marker, markersize, label
        options = _makie_options(; color, colormap, colorrange, linewidth, linestyle, marker, markersize)
        label isa AbstractVector && (label = nothing)
        return Makie.PlotSpec[
            Makie.PlotSpec(Makie.func2type(layer.draw!), layer.args...; layer.attributes...)
            for layer in _makie_alllayers(ax, options, label)
        ]
    end
    Makie.plotlist!(p, p.layerspecs)
    return p
end

_makie_childplots(p::_ChebfunPlot) = only(p.plots).plots

# As with Makie's Series recipe, expose the labeled children to axislegend.
function Makie.get_plots(p::_ChebfunPlot)
    labeled = filter(child -> haskey(child.attributes, :label) && child.label[] !== nothing, _makie_childplots(p))
    isempty(labeled) && p.label[] !== nothing && return [p]
    return labeled
end

function _makie_render(ax::ChebAxes; kwargs...)
    result = Makie.plot(ax; kwargs...)
    if ax.props.Legend !== nothing && result.axis isa Makie.Axis
        plots = filter(p -> haskey(p.attributes, :label) && p.label[] isa AbstractString &&
                            !isempty(p.label[]), _makie_childplots(result.plot))
        isempty(plots) || Makie.axislegend(result.axis, plots, [p.label[] for p in plots])
    end
    return result
end

function _makie_render(axes::AbstractVector{<:ChebAxes}; figure = (;), kwargs...)
    fig = Makie.Figure(; figure...)
    for (i, ax) in enumerate(axes)
        Makie.plot(fig[1, i], ax; kwargs...)
    end
    return fig
end

_makie_render(result) = result

Makie.plot(axes::AbstractVector{<:ChebAxes}; kwargs...) = _makie_render(axes; kwargs...)

plot(ax::ChebAxes, f::_MakieChebVector, args...) =
    (f isa ChebFun3v ? quiver3 : quiver)(ax, f, args...)
surface(ax::ChebAxes, f::Union{BallFun, ChebFun2v, ChebFun3}, args...) =
    (f isa ChebFun3 ? slice : surf)(ax, f, args...)
