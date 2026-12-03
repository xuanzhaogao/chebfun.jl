# Graphics ports for @ballfun and @ballfunv, using the ChebAxes primitives.

"""
    ax = Chebfun.plot([ax,] f::BallFun[, "WedgeAz" | "WedgePol"])

Plot slices of `f` on the unit ball. The wedge options show the ball with
an azimuthal or polar wedge removed, respectively.
"""
function plot(ax::ChebAxes, f::BallFun, varargin...)
    data = plotData(f, varargin...)
    hs = _ballfun_drawsurfaces!(ax, data)
    ax.output = (isempty(varargin) ? last(hs) : first(hs),)
    return ax
end

"""`surf([ax,] f::BallFun, args...)` is equivalent to `Chebfun.plot([ax,] f, args...)`."""
surf(ax::ChebAxes, f::BallFun, varargin...) = plot(ax, f, varargin...)

"""`slice([ax,] f::BallFun)` plots the cross sections at `x = 0`, `y = 0` and `z = 0`."""
function slice(ax::ChebAxes, f::BallFun)
    hs = _ballfun_drawsurfaces!(ax, sliceData(f))
    ax.output = (first(hs),)
    return ax
end

function _ballfun_drawsurfaces!(ax::ChebAxes, data::MStruct)
    plotOnHold = ishold(ax)
    hs = MStruct[]
    for s in data.surfaces
        h = _msurface!(ax, "surf", s.x, s.y, s.z, s.C, data.options...,
                       "FaceLighting", "phong")
        h._PlotSeries = _ballfun_surface_series
        push!(hs, h)
        hold(ax, true)
    end
    plotOnHold || hold(ax, false)
    _ballfun_plotlimits!(ax)
    ax.props.Light = "headlight"
    ax.props.Material = "dull"
    return hs
end

function _ballfun_plotlimits!(ax::ChebAxes)
    _axset!(ax, "XLim", [-1, 1], "YLim", [-1, 1], "ZLim", [-1, 1],
            "DataAspectRatio", [1, 1, 1])
end

"""
    axs = plotcoeffs([ax,] f::BallFun, args...)

Plot the maximum coefficient magnitudes in the radial, azimuthal and
polar directions on three axes with a shared logarithmic scale.
"""
function plotcoeffs(ax::ChebAxes, f::BallFun, varargin...)
    data = plotcoeffsData(f)
    isempty(data) && return ChebAxes[]
    axs = [ax, ChebAxes(), ChebAxes()]
    for (a, g, title, label) in zip(axs, (data.r, data.lambda, data.theta),
                                   ("Cols (r)", "Rows (lambda)", "Tubes (theta)"),
                                   ("Magnitude of coefficient", " ", " "))
        plotcoeffs(a, g, varargin...)
        _mylabel!(a, label)
        _mtitle!(a, title)
    end
    ylims = [get(a, "ylim") for a in axs]
    ylimNew = [minimum(first, ylims), maximum(last, ylims)]
    for a in axs
        _axset!(a, "YLim", ylimNew)
    end
    return axs
end

"""
    ax = Chebfun.quiver([ax,] v::BallFunv, args...)

Plot arrows of a vector field on the unit ball. Use `"numpts", n` to
set the grid resolution (default 25), or pass a scale factor (default 2.5,
nonpositive values disable automatic scaling). A standalone color
specifier or the `"Color"` property overrides magnitude coloring.
"""
function quiver(ax::ChebAxes, v::BallFunv, varargin...)
    data = quiverData(v, varargin...)
    options = data.options
    spec = isempty(options) ? nothing : _parseLineSpec(first(options))
    style = spec === nothing ? () : (first(options),)
    properties = options[length(style)+1:end]
    iseven(length(properties)) ||
        cheb_error("MATLAB:quiver:UnevenPvPairsCount", "Uneven parameter-value pairs.")
    scale = data.scale
    scale isa AbstractArray && length(scale) == 1 && (scale = only(scale))
    scale isa Real || cheb_error("MATLAB:quiver:InvalidAutoScaleFactor",
                                 "Scale argument must be a scalar double or 'off'.")
    marker = spec === nothing ? nothing : spec[2]
    markerDefaults = marker === nothing ? () : ("ShowArrowHead", "off")
    marker == "." && (markerDefaults = (markerDefaults..., "Marker", "none"))
    q = _mquiver!(ax, data.x, data.y, data.z, data.u, data.v, data.w,
                  style..., "AutoScale", scale > 0 ? "on" : "off",
                  "AutoScaleFactor", scale > 0 ? scale : 0.9,
                  markerDefaults..., properties...; dim3 = true)
    q._PlotSeries = _ballfun_quiver_series
    if data.color
        upper = isempty(data.mags) ? NaN : mmaximum(data.mags)
        upper > 0 || cheb_error("MATLAB:rulerFunctions:InvalidNumericLimits",
                                "Limits must be a 2-element vector of increasing numeric values.")
        q.Magnitude = data.mags
        _axset!(ax, "CLim", [0, upper])
    end
    _ballfun_plotlimits!(ax)
    _axset!(ax, "PlotBoxAspectRatio", [1, 1, 1])
    ax.output = (q,)
    return ax
end

"""`quiver3([ax,] v::BallFunv, args...)` plots the vector field in three dimensions."""
quiver3(ax::ChebAxes, v::BallFunv, varargin...) = quiver(ax, v, varargin...)

RecipesBase.@recipe _ballfun_recipe(f::BallFun, args...) = plot(ChebAxes(), f, args...)
RecipesBase.@recipe _ballfunv_recipe(f::BallFunv, args...) = quiver(ChebAxes(), f, args...)

# -------------------------------------------------------------------- scan ---
"""
    scan(f::BallFun)

Not supported for ballfuns (port of @ballfun/scan.m).
"""
scan(f::BallFun, varargin...) =
    cheb_error("CHEBFUN:BALLFUN:SLICE:fail", "Scan is not supported for ballfuns.")
