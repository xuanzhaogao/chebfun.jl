# Disk plots recorded in ChebAxes using the plotting component's primitives.

"""
    ax = Chebfun.plot([ax,] f::DiskFun, args...)

Plot the surface of `f` on the unit disk, viewed from above. With `"zebra"`,
colour the negative and nonnegative values black and white. With a line
specification, plot the pivots and, if a line style is specified, the radial
and angular slices through them.
"""
function plot(ax::ChebAxes, f::DiskFun, args...)
    if isempty(args)
        invoke(plot, Tuple{ChebAxes,SeparableApprox}, ax, f)
        isreal(f) && (ax.props.Colormap = "parula")
    else
        data = plotData(f, args...; holdState = ishold(ax))
        h = isfield(data, :pivots) ? _diskfun_drawpivots!(ax, data) : _sa_drawsurf!(ax, data)
        if isfield(data, :zebra)
            clim = norm(get(ax, "CLim"), Inf)
            _axset!(ax, "CLim", [-clim, clim])
            ax.props.Colormap = [0 0 0; 1 1 1]
            holdState = ishold(ax)
            hold(ax, true)
            _mplot!(ax, data.circleX, data.circleY, "k-", "Color", [0.2, 0.2, 0.2])
            hold(ax, holdState)
        end
        ax.output = (h,)
    end
    _axset!(ax, "PlotBoxAspectRatio", [1, 1, 1], "View", [0.0, 90.0])
    return ax
end

function _diskfun_drawpivots!(ax::ChebAxes, data::MStruct)
    holdState = ishold(ax)
    if !holdState
        _mplot!(ax, data.circleX, data.circleY, "--", "LineWidth", 0.5)
        hold(ax, true)
        _axset!(ax, "XLim", data.axis[1:2], "YLim", data.axis[3:4])
    end
    pivots = data.pivots
    h = _mplot!(ax, pivots[:, 1], pivots[:, 2], "Marker", data.marker,
                "LineStyle", "none", "Color", data.color, "MarkerSize", data.markerSize,
                data.options...)
    if data.lineStyle != "none"
        opts = ("LineStyle", data.lineStyle, "Color", data.color)
        _mplot!(ax, data.colSlices[:, 1], data.colSlices[:, 2], opts...)
        _mplot!(ax, real(data.rowCircs), imag(data.rowCircs), opts...)
    end
    hold(ax, holdState)
    return h
end

for kind in (:contour, :contourf, :contour3)
    @eval begin
        """
        Plot contours of a diskfun on a polar grid mapped to the unit disk.
        Supply the number of levels or their values, `"numpts", n` to set the
        sampling grid, or `"pivots", style` to overlay pivots on a line contour.
        Pass `theta, r` before the diskfun to supply your own polar grid.
        By default return the axes with the contour handle in `ax.output`.
        With `nargout=2`, return the contour matrix and its graphics handle.
        """
        $kind(f::DiskFun, args...; nargout::Int = 1) =
            $kind(ChebAxes(), f, args...; nargout)
        $kind(theta::AbstractArray{<:Number}, r::AbstractArray{<:Number},
              f::DiskFun, args...; nargout::Int = 1) =
            $kind(ChebAxes(), theta, r, f, args...; nargout)
        $kind(ax::ChebAxes, f::DiskFun, args...; nargout::Int = 1) =
            _diskfun_drawcontour!(ax, $(String(kind)),
                _diskfun_contourData(f, args...; kind = $(String(kind)), holdState = ishold(ax)), nargout)
        $kind(ax::ChebAxes, theta::AbstractArray{<:Number}, r::AbstractArray{<:Number},
              f::DiskFun, args...; nargout::Int = 1) =
            _diskfun_drawcontour!(ax, $(String(kind)),
                _diskfun_contourData(theta, r, f, args...; kind = $(String(kind))), nargout)
    end
end

function _diskfun_drawcontour!(ax::ChebAxes, kind, data::MStruct, nargout::Int)
    0 <= nargout <= 2 || throw(ArgumentError("expected nargout between 0 and 2"))
    if isempty(data.z)
        _newplot!(ax)
        ax.output = (MStruct[],)
        nargout == 2 && cheb_error("MATLAB:unassignedOutputs", "Empty diskfun has no contour outputs.")
        return ax
    end
    holdState = ishold(ax)
    if data.pivots !== nothing
        _diskfun_drawpivots!(ax, data.pivots)
        hold(ax, true)
    end
    h = _mcontour!(ax, kind, data.x, data.y, data.z, data.args...)
    _axset!(ax, "PlotBoxAspectRatio", [1, 1, 1])
    if kind != "contour3"
        hold(ax, true)
        _mplot!(ax, data.circleX, data.circleY, "k-", "LineWidth", 0.3)
        if !holdState
            _axset!(ax, "XLim", data.axis[1:2], "YLim", data.axis[3:4])
        end
    end
    hold(ax, holdState)
    ax.output = nargout == 2 ? (_mcontour_matrix(h), h) : (h,)
    nargout == 2 && return ax.output
    return ax
end

# WATERFALL evaluates the slices on the rectangular domain of the CDR.
waterfall(ax::ChebAxes, f::DiskFun, args...) = waterfall(ax, cart2pol(f, "cdr"), args...)

"""
    ax = plotcoeffs2([ax,] f::DiskFun)

Stem plot of the magnitudes of the Fourier–Chebyshev coefficients on a
logarithmic scale.
"""
function plotcoeffs2(ax::ChebAxes, f::DiskFun)
    invoke(plotcoeffs2, Tuple{ChebAxes,SeparableApprox}, ax, f)
    _mtitle!(ax, "2D Fourier-Chebyshev coefficients")
    _mxlabel!(ax, "Wave number (rows)")
    _mylabel!(ax, "Degree of Chebyshev polynomial (columns)")
    return ax
end

"""
    ax = Chebfun.quiver([ax,] F::DiskFunv, args...)
    ax = Chebfun.quiver([ax,] f::DiskFun, g::DiskFun, args...)
    ax = Chebfun.quiver([ax,] x, y, F::DiskFunv, args...)
    ax = Chebfun.quiver([ax,] x, y, f::DiskFun, g::DiskFun, args...)

Plot the vector field on the unit disk. Arrow positions are Cartesian
coordinates, either supplied by `x`, `y` or placed on concentric circles
with density `"numpts", n`. A scale of zero disables automatic scaling.
"""
quiver(ax::ChebAxes, F::DiskFunv, args...) = _diskfun_drawquiver!(ax, quiverData(F, args...))
quiver(ax::ChebAxes, f::DiskFun, g::DiskFun, args...) =
    _diskfun_drawquiver!(ax, quiverData(f, g, args...))
quiver(ax::ChebAxes, x::Union{Number,AbstractArray{<:Number}}, y::Union{Number,AbstractArray{<:Number}},
       F::DiskFunv, args...) = _diskfun_drawquiver!(ax, quiverData(x, y, F, args...))
quiver(ax::ChebAxes, x::Union{Number,AbstractArray{<:Number}}, y::Union{Number,AbstractArray{<:Number}},
       f::DiskFun, g::DiskFun, args...) = _diskfun_drawquiver!(ax, quiverData(x, y, f, g, args...))

function _diskfun_drawquiver!(ax::ChebAxes, data::MStruct)
    isempty(data) && return _quiverdata!(ax, data)
    holdState = ishold(ax)
    if !holdState
        _mplot!(ax, data.circleX, data.circleY, "k--")
        hold(ax, true)
    end
    opts = data.options
    if !isempty(opts) && opts[1] isa Real
        scale = opts[1]
        opts = scale == 0 ? vcat(opts[2:end], ["AutoScale", "off"]) :
               vcat(opts[2:end], ["AutoScaleFactor", scale])
    end
    h = _mquiver!(ax, data.x, data.y, data.u, data.v, opts...)
    if !holdState
        x, y, _, u, v, _ = _quiver_scaled(h)
        lim = max(1.0, maximum(abs, x .+ u), maximum(abs, y .+ v))
        _axset!(ax, "XLim", [-lim, lim], "YLim", [-lim, lim], "DataAspectRatio", [1, 1, 1])
        hold(ax, false)
    end
    ax.output = (h,)
    return ax
end

RecipesBase.@recipe _diskfunv_recipe(F::DiskFunv, args...) = quiver(ChebAxes(), F, args...)
