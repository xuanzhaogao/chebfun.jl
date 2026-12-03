# Draw the SPHEREFUN and SPHEREFUNV plot data on the package's MATLAB-style axes.

function _spherefun_setlimits!(ax::ChebAxes, lim)
    return _axset!(ax, "XLim", lim, "YLim", lim, "ZLim", lim)
end

function _spherefun_drawbackground!(ax::ChebAxes, color)
    X, Y, Z = _spherefunv_sphere(101)
    h = _msurface!(ax, "surf", 0.99 .* X, 0.99 .* Y, 0.99 .* Z, ones(size(X)),
                   "EdgeColor", "none", "FaceColor", color)
    h._MeshFaceColors = true
    return h
end

function _spherefun_drawsurface!(ax::ChebAxes, data)
    holdState = ishold(ax)
    h = _sa_drawsurf!(ax, data)
    h._MeshFaceColors = true
    onSphere = isfield(data, :lim)
    if isfield(data, :gridLam)
        hold(ax, true)
        for grid in (data.gridLam, data.gridTh)
            if onSphere
                _mplot!(ax, grid.x, grid.y, grid.z, data.gridLineType; dim3 = true)
            else
                _mplot!(ax, grid.x, grid.y, data.gridLineType)
            end
        end
    end
    if onSphere
        _spherefun_setlimits!(ax, data.lim)
    elseif !holdState
        ax.props.View = [0.0, 90.0]
        ax.props.Visible = "off"
    end
    if !holdState
        _axset!(ax, "DataAspectRatio", [1, 1, 1])
        hold(ax, false)
    end
    ax.output = (h,)
    return ax
end

"""
    surf([ax,] f::SphereFun, args...)

Plot a function on the surface of the sphere. Use `"grid"` with an optional
line specification to add longitude and latitude lines, `"projection"` to
select a map projection or the `"bumpy"` sphere, and `"numpts"` for the sample
grid size. Additional name-value arguments specify surface properties.
"""
function surf(ax::ChebAxes, f::SphereFun, varargin...)
    if isempty(f)
        ax.output = (_msurface!(ax, "surf", zeros(0, 0)),)
        return ax
    end
    return _spherefun_drawsurface!(ax, surfData(f, varargin...))
end

function surface(ax::ChebAxes, f::SphereFun, varargin...)
    if isempty(f)
        ax.output = (_msurface!(ax, "surf", zeros(0, 0); lowlevel = true),)
        return ax
    end
    return invoke(surface, Tuple{ChebAxes,SeparableApprox,Vararg{Any}}, ax, f, varargin...)
end

function _spherefun_drawpivots!(ax::ChebAxes, data)
    holdState = ishold(ax)
    if !holdState
        hold(ax, true)
        _spherefun_drawbackground!(ax, [1.0, 1.0, 0.8])
    end
    P = data.pivots
    h = _mplot!(ax, P[:, 1], P[:, 2], P[:, 3], "Marker", data.marker,
                "LineStyle", "none", "Color", data.color, "MarkerSize", data.markerSize,
                data.options...; dim3 = true)
    if isfield(data, :colCircs)
        for L in (data.colCircs, data.rowCircs)
            _mplot!(ax, L[:, 1], L[:, 2], L[:, 3], "LineStyle", data.lineStyle,
                    "Color", data.color, "LineWidth", 1; dim3 = true)
        end
    end
    if !holdState
        ax.props.View = data.view
        _axset!(ax, "DataAspectRatio", [1, 1, 1])
        hold(ax, false)
    end
    ax.output = (h,)
    return ax
end

"""
    Chebfun.plot([ax,] f::SphereFun, args...)

Plot the SPHEREFUN on the sphere, or show a domain coloring plot for a complex
function. A line specification draws the pivots and their row and column
slices. Use `"zebra"` to shade negative values black and nonnegative values
white.
"""
function plot(ax::ChebAxes, f::SphereFun, varargin...)
    if isempty(f)
        return surf(ax, f, varargin...)
    elseif isempty(varargin) && !isreal(f)
        return invoke(plot, Tuple{ChebAxes,SeparableApprox}, ax, f)
    end
    data = plotData(f, varargin...)
    if isfield(data, :pivots)
        return _spherefun_drawpivots!(ax, data)
    end
    _spherefun_drawsurface!(ax, data)
    if isfield(data, :zebra)
        cl = maximum(abs, get(ax, "CLim"))
        _axset!(ax, "CLim", [-cl, cl])
        ax.props.Colormap = [0 0 0; 1 1 1]
    elseif isempty(varargin)
        ax.props.Colormap = "parula"
    end
    return ax
end

function _spherefun_drawcontour!(ax::ChebAxes, f::SphereFun, raised, varargin)
    holdState = ishold(ax)
    data = raised ? contour3Data(f, varargin...) : contourData(f, varargin...)
    if isempty(f)
        ax.output = (_mcontour!(ax, raised ? "contour3" : "contour",
                                Float64[], Float64[], zeros(0, 0), [0.0, 0.0]),)
        return ax
    end

    style = data.style
    withPivots = !raised && data.pivots !== nothing
    if withPivots
        _spherefun_drawpivots!(ax, data.pivots)
        hold(ax, true)
    elseif !holdState
        if raised
            _newplot!(ax)
            ax.props.XGrid = ax.props.YGrid = ax.props.ZGrid = "on"
            _spherefun_setlimits!(ax, data.lim)
        else
            h = _spherefun_drawbackground!(ax, fill(250 / 255, 3))
            # Keep the nominal sphere bounds in auto mode even though the
            # background is shrunk to keep the lines visible.
            h._AutoLimits = data.lim
        end
        _axset!(ax, "DataAspectRatio", [1, 1, 1])
        hold(ax, true)
    end
    raised && (ax.props.View = [-37.5, 30.0])

    palette = _spherefun_parula(length(data.levelList))
    for (L, level) in zip(data.lines, data.levels)
        color = style.LineColor isa AbstractVector ? style.LineColor :
            palette[searchsortedfirst(data.levelList, level), :]
        _mplot!(ax, L[1, :], L[2, :], L[3, :], "LineWidth", style.LineWidth,
                "Color", color, "LineStyle", style.LineStyle; dim3 = true)
    end
    hold(ax, holdState || withPivots)
    ax.output = ()
    return ax
end

"""
    Chebfun.contour([ax,] f::SphereFun, args...)
    contour3([ax,] f::SphereFun, args...)

Draw level curves on the unit sphere or, with `contour3`, at heights scaled
by the values of the level curves. Pass the number of levels or a vector of
levels, and use `"numpts"` to set the sample grid size. `contour` also accepts
`"pivots", style`.
"""
contour(ax::ChebAxes, f::SphereFun, varargin...) = _spherefun_drawcontour!(ax, f, false, varargin)
contour3(ax::ChebAxes, f::SphereFun, varargin...) = _spherefun_drawcontour!(ax, f, true, varargin)

"""
    contourf([ax,] f::SphereFun, args...; nargout=1)

Draw filled contours in longitude and colatitude as in SEPARABLEAPPROX.
With `nargout=2`, return the contour matrix and its graphics handle.
"""
function contourf(ax::ChebAxes, f::SphereFun, varargin...; nargout::Int = 1)
    0 <= nargout <= 2 || throw(ArgumentError("expected nargout between 0 and 2"))
    data = _sa_contourData("contourf", f, varargin...)
    withPivots = isfield(data, :pivots) && data.pivots !== nothing
    if withPivots
        _spherefun_drawpivots!(ax, data.pivots)
        hold(ax, true)
    end
    args = isempty(f) ? ([0.0, 0.0],) : data.args
    h = _mcontour!(ax, "contourf", data.x, data.y, data.z, args...)
    h._FromSphereFun = true
    withPivots && hold(ax, false)
    return _mcontour_outputs!(ax, h, nargout)
end

function contourf(ax::ChebAxes, x::_SANum, y::_SANum, f::SphereFun, varargin...; nargout::Int = 1)
    0 <= nargout <= 2 || throw(ArgumentError("expected nargout between 0 and 2"))
    data = _sa_contourData("contourf", x, y, f, varargin...)
    h = _mcontour!(ax, "contourf", data.x, data.y, data.z, data.args...)
    h._FromSphereFun = true
    return _mcontour_outputs!(ax, h, nargout)
end

"""Plot the absolute values of the bivariate Fourier coefficients on a logarithmic z-scale."""
function plotcoeffs2(ax::ChebAxes, f::SphereFun)
    data = plotcoeffs2Data(f)
    h = _mstem3!(ax, data.x, data.y, data.z, "fill", "markerfacecolor", "k", "markeredgecolor", "k")
    _axset!(ax, "ZScale", "log", "View", [40.0, 20.0])
    _mtitle!(ax, "2D Fourier coefficients")
    _mxlabel!(ax, "Wave number (rows)")
    _mylabel!(ax, "Wave number (columns)")
    _mzlabel!(ax, "Magnitude of coefficient")
    ax.output = (h,)
    return ax
end

function _spherefun_drawquiver!(ax::ChebAxes, data; holdBeforeBackground::Bool = false)
    if isempty(data)
        empty = Float64[]
        ax.output = (_mquiver!(ax, empty, empty, empty, empty),)
        return ax
    end
    holdState = ishold(ax)
    if !holdState
        holdBeforeBackground && hold(ax, true)
        _msurface!(ax, "surf", data.sphereX, data.sphereY, data.sphereZ,
                   ones(size(data.sphereX)), "EdgeColor", "none", "FaceColor", data.sphereColor)
        hold(ax, true)
    end
    options = isfield(data, :scale) ? ("AutoScaleFactor", data.scale) : ()
    h = _mquiver!(ax, data.x, data.y, data.z, data.u, data.v, data.w, data.color,
                  options...; dim3 = true)
    if !holdState
        hold(ax, false)
        ax.props.View = [-37.5, 30.0]
        _axset!(ax, "DataAspectRatio", [1, 1, 1])
        _spherefun_setlimits!(ax, [-1.0, 1.0])
    end
    ax.output = (h,)
    return ax
end

"""
    Chebfun.quiver([ax,] F::SphereFunv)
    Chebfun.quiver([ax,] fx::SphereFun, fy::SphereFun, fz::SphereFun)

Draw a Cartesian vector field on icosahedral nodes on the sphere.
For a SPHEREFUNV, `quiver3` is equivalent to `quiver`.
"""
quiver(ax::ChebAxes, F::SphereFunv) = _spherefun_drawquiver!(ax, quiverData(F))
quiver(ax::ChebAxes, fx::SphereFun, fy::SphereFun, fz::SphereFun) =
    _spherefun_drawquiver!(ax, quiverData(fx, fy, fz); holdBeforeBackground = true)
quiver3(ax::ChebAxes, F::SphereFunv, varargin...) = quiver(ax, F, varargin...)
quiver3(ax::ChebAxes, f::SphereFun, varargin...) = quiver3Data(f, varargin...)

"""
    spherefun_plotEarth([ax,] linespec = "k-")

Plot the outlines of Earth's landmasses on a sphere. The optional line
specification controls the style of the outlines.
"""
spherefun_plotEarth(linespec::Union{AbstractString,Symbol} = "k-") =
    spherefun_plotEarth(ChebAxes(), linespec)
function spherefun_plotEarth(ax::ChebAxes, linespec::Union{AbstractString,Symbol} = "k-")
    # Chebfun's CoastData.mat `coast` array in column-major, little-endian Float64.
    file = joinpath(@__DIR__, "CoastData.bin")
    coast = try
        reshape(reinterpret(Float64, ltoh.(reinterpret(UInt64, read(file)))), :, 3)
    catch
        cheb_error("CHEBFUN:SPHEREFUN:PLOTEARTH:coastDataNotFound",
                   "File containing the coast line data could not be found. Try reinstalling chebfun.")
    end
    holdState = ishold(ax)
    if !holdState
        _spherefun_drawbackground!(ax, ones(3))
        _axset!(ax, "DataAspectRatio", [1, 1, 1])
        hold(ax, true)
    end
    h = _mplot!(ax, coast[:, 1], coast[:, 2], coast[:, 3], linespec; dim3 = true)
    hold(ax, holdState)
    ax.output = (h,)
    return ax
end
RecipesBase.@recipe _spherefun_recipe(f::SphereFun, args...) = plot(ChebAxes(), f, args...)
RecipesBase.@recipe _spherefunv_recipe(F::SphereFunv) = quiver(ChebAxes(), F)

"""quiver3 is not supported for SPHEREFUN (port of @spherefun/quiver3.m)."""
quiver3Data(f::SphereFun, varargin...) =
    cheb_error("CHEBFUN:SPHEREFUN:QUIVER3:notSupported",
               "quiver3 is not yet supported for SPHEREFUN.")
