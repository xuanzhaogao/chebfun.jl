# Ports of @chebfun/plot.m, plot3.m, loglog.m, semilogx.m, semilogy.m.
#
# Data functions: they record in a `ChebAxes` what MATLAB draws (see
# graphics.jl) and return the axes; the MATLAB outputs (graphics handles) are
# in `ax.output`.  `Makie.plot(f, ...)` uses the same graphics data.

_pfieldor(s::MStruct, k::Symbol, default) = isfield(s, k) ? getproperty(s, k) : default

"""
    result = Chebfun.plot(f, args...)
    ax = Chebfun.plot(ax::ChebAxes, f, args...)

Plot the CHEBFUN `f` as in MATLAB's `@chebfun/plot.m`. The first form
returns a Makie `FigureAxisPlot` that can be destructured as
`fig, axis, curve`. Pass a [`ChebAxes`](@ref) to record the graphics and
return that same axes object, respecting its hold state.

Supported MATLAB call forms include

* `plot(f)`: `f` against its independent variable (a complex `f` is plotted
  as `plot(real(f), imag(f))`); `plot(f, g)`: `g` against `f`;
  quasimatrices and array-valued CHEBFUNs give one curve per column;
* `plot(f, S)` with a MATLAB LineSpec `S` (`"r--"`, `"-o"`, `".k"`, ...);
  markers are drawn at the grid points used to represent `f`;
* `plot(f1, S1, g1, f2, g2, S2, ...)`, with numeric data mixed in
  (`plot(f, "b", x, y, "or")`);
* name-value pairs (`"LineWidth", 2`, `"Color", [.6 0 0]`, `"MarkerSize"`,
  abbreviations like `"linew"`), `"JumpLine"` / `"DeltaLine"` styles (e.g.
  `"jumpline", "r-"`, `"jumpline", "none"`, `"jumpline", ["LineStyle", "--"]`),
  `"interval", [a, b]` (or `plot(f, [a, b])`), and the deprecated `"numpts"`.

`ax.output = (hLine, hPoint, hJump, hDelta, hDummy)`: vectors of line objects
(MStructs with `XData`, `YData`, `Color`, `LineStyle`, `Marker`, ...) for the
curves, the marks at the grid points (`LineStyle = "none"`), the dotted jump
lines, the delta functions and the (NaN) legend entries.  Axis limits are set
as MATLAB does (`get(ax, "xlim")`, `ax.props.XLimMode`).
"""
plot(varargin...) = _makie_render(plot(ChebAxes(), varargin...))

function plot(ax::ChebAxes, varargin...)
    # MATLAB dispatches here when any argument is a CHEBFUN; otherwise it is
    # the built-in PLOT.
    if !any(v -> v isa AbstractChebfun, varargin)
        hs = _mplot!(ax, varargin...)
        ax.output = (hs,)
        return ax
    end
    return _chebfun_plot(ax, varargin...)
end

function _chebfun_plot(ax::ChebAxes, varargin...)
    varargin = collect(Any, varargin)
    nargin = length(varargin)

    ## Deal with an empty input:
    if isempty(varargin[1])
        hs = _mplot!(ax, zeros(0, 0))
        ax.output = (hs,)
        return ax
    end

    ## Initialization:

    # Store the hold state of the current axis:
    holdState = ishold(ax)

    # Store the current X and Y-limits, and whether ylim is in manual or auto mode.
    if holdState
        xLimCurrent = get(ax, "xlim")
        yLimCurrent = get(ax, "ylim")
        yLimModeCurrent = get(ax, "ylimmode")
    end

    # Initialize flags:
    isComplex = false
    intervalIsSet = false

    # Initialize XLIM and YLIM. Note that the first entries are initialized to be
    # UPPER limits on the LOWER parts of the axes, while the second entries
    # correspond to LOWER bounds on the UPPER parts of the axes. Hence, this
    # somewhat strange convention.
    xLim = [Inf, -Inf]
    yLim = [Inf, -Inf]
    defaultXLim = 1
    defaultYLim = 1

    # Check to see if the 'interval' flag has been set:
    interval = nothing
    loc = findfirst(v -> _mstrcmpi(v, "interval"), varargin)
    if loc !== nothing
        interval = varargin[loc+1]
        deleteat!(varargin, loc:loc+1)
        intervalIsSet = true
    else
        # Allow plot(f, [a, b]) as shorthand for plot(f, 'interval', [a, b]):
        locs = findall(v -> v isa AbstractChebfun, varargin)
        for l in locs
            if l < nargin && _isnumarg(varargin[l+1])
                interval = varargin[l+1]
                deleteat!(varargin, l + 1)
                intervalIsSet = true
                break
            end
        end
    end

    # Support 'interval' by evaluating on a fixed grid size (2000 points). See #602.
    if intervalIsSet
        interval = Float64.(vec(collect(interval)))
        for k in eachindex(varargin)
            if varargin[k] isa AbstractChebfun
                fk = varargin[k]
                dom = munique([domain(fk); interval])
                dom = dom[.!((dom .< interval[1]) .| (dom .> interval[end]))]
                varargin[k] = chebfun(VecOp(x -> feval(fk, x)), dom, 2000)
            end
        end
    end

    # Initialise storage:
    lineData = Any[]
    pointData = Any[]
    jumpData = Any[]
    deltaData = Any[]
    jumpLineIsSet = any(v -> _isstr(v) && _mstrcmpi(v, "JumpLine"), varargin)

    # Remove global plotting options from input arguments.
    lineStyle, pointStyle, jumpStyle, deltaStyle, varargin =
        chebfun_parsePlotStyle(varargin...)

    ## Preparation of the data:

    # (As in MATLAB, newData is not reset between groups of arguments: indexed
    # assignments below may leave entries of a previous group in place.)
    newData = MStruct[]

    # Get the data for plotting from PLOTDATA():
    while !isempty(varargin)
        # Acquire plotting data for each CHEBFUN / pair of CHEBFUNs:
        if length(varargin) > 1 && (varargin[2] isa AbstractChebfun || _isnumarg(varargin[2]))
            # PLOT(f, g).
            # Remove CHEBFUN objects from array input:
            f = varargin[1]
            g = varargin[2]
            deleteat!(varargin, 1:2)

            # We can only plot real against real:
            isComplex = false
            if !_isrealarg(f) || !_isrealarg(g)
                cheb_warn("CHEBFUN:CHEBFUN:plot:complex",
                          "Imaginary parts of complex X and/or Y arguments ignored.")
                f = _realarg(f)
                g = _realarg(g)
            end

            # Call PLOTDATA():
            if _isnumarg(f)
                # For plotting numeric data in a CHEBFUN/PLOT() call.
                nd = plotData(ChebFun())
                nd.xLine = f
                nd.yLine = g
                nd.xPoints = f
                nd.yPoints = g
                nd.xJumps = NaN
                nd.yJumps = NaN
                nd.xDeltas = NaN
                newData = MStruct[nd]
            elseif numel(f) == 1 && numel(g) == 1
                # Array-valued CHEBFUN case:
                newData = MStruct[plotData(_asChebFun(f), _asChebFun(g))]
            else
                # QUASIMATRIX case:
                fc = vec(num2cell(f))
                gc = vec(num2cell(g))
                if length(fc) > 1 && length(gc) > 1
                    if length(fc) != length(gc)
                        cheb_error("CHEBFUN:CHEBFUN:plot:dim",
                                   "CHEBFUN objects must have the same number of columns.")
                    end
                    for k in eachindex(fc)
                        _setindex_grow!(newData, plotData(fc[k], gc[k]), k)
                    end
                elseif length(fc) > 1 && length(gc) == 1
                    for k in eachindex(fc)
                        _setindex_grow!(newData, plotData(fc[k], gc[1]), k)
                    end
                elseif length(fc) == 1 && length(gc) > 1
                    for k in 1:length(fc)
                        _setindex_grow!(newData, plotData(fc[1], gc[k]), k)
                    end
                end
            end

        else  # PLOT(f).

            # Remove CHEBFUN from array input:
            f = varargin[1]
            deleteat!(varargin, 1)
            isComplex = !_isrealarg(f)

            # Loop over the columns:
            for k in 1:numel(f)
                fk = _plotcolumn(f, k)
                if isComplex
                    _setindex_grow!(newData, plotData(real(fk), imag(fk)), k)
                else
                    _setindex_grow!(newData, plotData(fk), k)
                end
            end
        end

        # Style data.
        pos = 0
        styleData = Any[]

        lv = length(varargin)
        # Find the location of the next CHEBFUN in the input array:
        while pos < lv && !(varargin[pos+1] isa AbstractChebfun)
            if pos + 1 < lv && _isnumarg(varargin[pos+1]) && _isnumarg(varargin[pos+2])
                break
            end
            pos = pos + 1
        end

        if pos > 0
            styleData = varargin[1:pos]
            deleteat!(varargin, 1:pos)
            # Remove deprecated 'numpts' option:
            idx = findfirst(v -> _isstr(v) && _mstr(v) == "numpts", styleData)
            if idx !== nothing
                deleteat!(styleData, idx:(idx+1))
            end
        end

        # Loop over the columns:
        for k in eachindex(newData)
            nd = newData[k]
            # Update axis limits:
            xLim = [mmin(Float64(nd.xLim[1]), xLim[1]), mmax(Float64(nd.xLim[2]), xLim[2])]
            yLim = [mmin(Float64(nd.yLim[1]), yLim[1]), mmax(Float64(nd.yLim[2]), yLim[2])]

            # Append new data:
            append!(lineData, Any[nd.xLine, nd.yLine, styleData...])
            append!(pointData, Any[nd.xPoints, nd.yPoints, styleData...])
            append!(jumpData, Any[nd.xJumps, nd.yJumps, styleData...])
            _setindex_grow!(deltaData,
                            Any[nd.xDeltas, nd.yDeltas, _pfieldor(nd, :yDeltaBase, zeros(0, 0)),
                                styleData], k)

            defaultXLim = defaultXLim & Int(nd.defaultXLim)
            defaultYLim = defaultYLim & Int(nd.defaultYLim)
        end

        # If xLim(1) == xLim(2), let Matlab figure out a proper xLim:
        if xLim[2] - xLim[1] == 0
            defaultXLim = 1
        end

        # If yLim(1) == yLim(2), let Matlab figure out a proper yLim:
        if yLim[2] - yLim[1] == 0
            defaultYLim = 1
        end
    end

    ## Plotting starts here:

    # Acquire initial color cycle.
    if !holdState
        _setCOI!(ax, 1)
    end
    originalColorOrder = ax.props.ColorOrderIndex

    # Plot the lines:
    h1 = _mplot!(ax, lineData...)
    _mset!(h1, "Marker", "none", lineStyle...)

    # Ensure the plot is held:
    hold(ax, true)

    # Get color cycle prior to point plot.
    newColorOrder = ax.props.ColorOrderIndex
    _setCOI!(ax, originalColorOrder)

    # Plot the points:
    h2 = _mplot!(ax, pointData...)
    # Change the style accordingly:
    _mset!(h2, "LineStyle", "none", pointStyle...)
    if intervalIsSet
        # Markers are meaningless if the 'interval' flag is used.
        _mset!(h2, "Marker", "none", pointStyle...)
    end

    # Reset color cycle prior to jump plot.
    _setCOI!(ax, originalColorOrder)

    # Plot the jumps:
    if isempty(jumpData) || _isstr(jumpData[1])
        jumpData = Any[zeros(0, 0)]
    end
    h3 = _mplot!(ax, jumpData...)
    # Change the style accordingly:
    if !isempty(jumpStyle)
        _mset!(h3, jumpStyle...)
    end
    if !jumpLineIsSet
        if isComplex
            _mset!(h3, "LineStyle", "none")
        else
            _mset!(h3, "LineStyle", ":")
        end
        _mset!(h3, "Marker", "none")
    end

    # Plot the Delta functions:
    if isempty(deltaData) || !_isnumarg(deltaData[1][1])
        h4 = _mplot!(ax, zeros(0, 0))
    else
        h4 = _chebfun_plot_plotDeltas(ax, deltaData)
    end
    if !isempty(deltaStyle)
        _mset!(h4, deltaStyle...)
    end

    # Reset colors prior to legend data plot.
    _setCOI!(ax, originalColorOrder)

    # Generate data for the dummy plot for the legend.  dummyData is the same as
    # lineData but with the numeric entries replaced by NaNs of suitable dimension
    # so that they don't show up on the plot but are still "active" for the legend.
    dummyData = copy(lineData)
    for i in eachindex(dummyData)
        if _isnumarg(lineData[i])
            dummyData[i] = fill(NaN, 1, size(_pmat(dummyData[i]), 2))
        end
    end

    # Plot the dummy data, which includes both line and point style:
    hDummy = _mplot!(ax, dummyData...)
    if !isempty(lineStyle) || !isempty(pointStyle)
        _mset!(hDummy, lineStyle..., pointStyle...)
    end

    # Reset colors prior to legend data plot.
    _setCOI!(ax, newColorOrder)

    ## Setting xLim and yLim:

    # If holding, then make sure not to shrink the X-limits.
    if holdState
        xLim = [mmin(xLimCurrent[1], xLim[1]), mmax(xLimCurrent[2], xLim[2])]
        yLim = [mmin(yLimCurrent[1], yLim[1]), mmax(yLimCurrent[2], yLim[2])]
    end

    # We always want to set the x-limits. Otherwise, plots like
    #   plot(chebfun(@(x) sin(x), [0 pi])
    # will have extra white space around the ends of the domain, and look ugly.
    if xLim[2] - xLim[1] != 0
        _axset!(ax, "xLim", xLim)
    end

    # Set the Y-limits if appropriate values have been suggested, or if we were
    # holding on when we entered this method:
    if (defaultYLim == 0 || (holdState && yLimModeCurrent == "manual")) &&
            (yLim[2] - yLim[1] != 0)
        _axset!(ax, "yLim", yLim)
    end

    ## Misc:

    # Return hold state to what it was before:
    if !holdState
        hold(ax, false)
    end

    # We don't want these guys to be included in LEGEND(), so we turn them off.
    _mset!(h1, "handlevisibility", "off")
    _mset!(h2, "handlevisibility", "off")
    _mset!(h3, "handlevisibility", "off")
    _mset!(h4, "handlevisibility", "off")

    # Ensure that the both the handle for the dummy plot and the dummy plot itself
    # are visible for LEGEND().
    _mset!(hDummy, "handlevisibility", "on", "visible", "on")

    ax.output = (h1, h2, h3, h4, hDummy)
    return ax
end

# MATLAB A(k) = v for a growing vector.
function _setindex_grow!(A::AbstractVector, v, k::Integer)
    if k <= length(A)
        A[k] = v
    else
        k == length(A) + 1 || cheb_error("CHEBFUN:plot:index", "Index out of range.")
        push!(A, v)
    end
    return A
end

_isrealarg(f::AbstractChebfun) = isreal(f)
_isrealarg(x) = isreal(x)
_realarg(f::AbstractChebfun) = real(f)
_realarg(x) = real.(x)
_asChebFun(f::ChebFun) = f
_asChebFun(F::Quasimatrix) = F.columns[1]
_plotcolumn(f::ChebFun, k) = f
_plotcolumn(F::Quasimatrix, k) = F.columns[k]

# Plots delta functions.
function _chebfun_plot_plotDeltas(ax::ChebAxes, deltaData)
    h = MStruct[]
    for k in eachindex(deltaData)
        # Set color for the next delta function plot.
        _setCOI!(ax, k)
        append!(h, _chebfun_plot_plotDeltasForOneFunction(ax, deltaData[k]...))
    end
    return h
end

# Plots delta functions for one function.
function _chebfun_plot_plotDeltasForOneFunction(ax::ChebAxes, varargin...)
    varargin = collect(Any, varargin)
    h = MStruct[]
    while !isempty(varargin)
        # Extract data which is in triplets:
        xData = varargin[1]  # locations of delta functions
        yData = varargin[2]  # magnitude of delta functions
        yBase = varargin[3]  # starting height for delta functions

        # Delete these arguments, since they have been copied:
        deleteat!(varargin, 1:3)

        # Handle the delta style argument:
        style = ""
        if !isempty(varargin[1]) && varargin[1] isa AbstractVector
            style = varargin[1][1]
        end
        deleteat!(varargin, 1)

        # Ignore complete NaN data:
        if all(isnan, xData)
            continue
        end

        local fullData
        if _isnumarg(xData)
            xData = vec(_pmat(xData))
            yData = vec(_pmat(yData))
            yBase = vec(_pmat(yBase))
            # Remove mixed NaN data:
            nanIdx = isnan.(xData)
            xData = xData[.!nanIdx]
            yData = yData[.!nanIdx]
            yBase = yBase[.!nanIdx]

            # merge duplicate delta functions.
            yData, xData, dupIdx = deltafun_mergeColumns(rowmat(yData), rowmat(xData))
            xData = vec(xData)
            yData = vec(yData)

            # For delta functions at discontinuities, set the base value to the
            # average of the function values:
            yBase = copy(yBase)
            yBase[dupIdx .- 1] = 1 / 2 .* (yBase[dupIdx .- 1] .+ yBase[dupIdx])
            deleteat!(yBase, dupIdx)
            yFinish = yBase .+ yData

            # Add NaNs in order to plot isolated vertical lines:

            # NaNs for xData:
            xFullData = zeros(3 * length(xData))
            xFullData[1:3:end] = xData
            xFullData[2:3:end] = xData
            xFullData[3:3:end] .= NaN

            # NaNs for yData
            yFullData = zeros(3 * length(xData))
            yFullData[1:3:end] = yBase
            yFullData[2:3:end] = yFinish
            yFullData[3:3:end] .= NaN

            fullData = Any[xFullData, yFullData, style]
        end

        # Plot the vertical lines:
        hj = _mplot!(ax, fullData...)
        push!(h, hj[1])

        # Plot the markers for delta functions:
        marker = "^"
        for jj in eachindex(xData)
            # For positive delta functions, we plot an arrow:
            if yData[jj] >= 0
                marker = "^"
            end
            # For negative delta functions, we plot a v:
            if yData[jj] < 0
                marker = "v"
            end

            # Plot the markers and match the color with the delta lines:
            hjj = _mplot!(ax, xData[jj], yFinish[jj], marker, "markersize", 6,
                          "linestyle", "none", "handlevisibility", "off")
            _mset!(hjj, "color", hj[1].Color)
            _mset!(hjj, "markerfacecolor", hj[1].Color)
            # (Same colour as the delta line, also when rendered.)
            hjj[1]._ColorIndex = hj[1]._ColorIndex
        end
    end
    return h
end

"""
    ax = plot3(f, g, h, args...)
    ax = plot3(ax::ChebAxes, f, g, h, args...)

Port of @chebfun/plot3.m: the data of a plot of the curve `(f, g, h)` in
3-space (CHEBFUNs, array-valued CHEBFUNs or quasimatrices with the same number
of columns), recorded in a `ChebAxes`.  A LineSpec and name-value pairs may
follow, as for [`Chebfun.plot`](@ref).  `ax.output = (hLine, hPoint, hJump,
hDummy)`.  (Also the lower-level FUN and tech classes: `plot3(f, g, h)` for
CHEBTECHs, ...)
"""
plot3(f, g, h, varargin...) = _makie_render(plot3(ChebAxes(), f, g, h, varargin...))

function plot3(ax::ChebAxes, f::AbstractChebfun, g::AbstractChebfun, h::AbstractChebfun,
               varargin...)
    ## Deal with an empty input:
    if isempty(f) || isempty(g) || isempty(h)
        hs = _mplot!(ax, zeros(0, 0), zeros(0, 0), zeros(0, 0); dim3 = true)
        ax.output = (hs,)
        return ax
    end

    ## Initialization:

    # Store the hold state of the current axis:
    holdState = ishold(ax)

    # We can only plot real against real:
    if !isreal(f) || !isreal(g) || !isreal(h)
        cheb_warn("CHEBFUN:CHEBFUN:plot:complex",
                  "Warning: Imaginary parts of complex X, Y, and/or Z arguments ignored.")
    end
    f = real(f)
    g = real(g)
    h = real(h)

    # Call PLOTDATA():
    if numel(f) == 1 && numel(g) == 1 && numel(h) == 1
        # Array-valued CHEBFUN case:
        newData = MStruct[plotData(_asChebFun(f), _asChebFun(g), _asChebFun(h))]
    else
        # QUASIMATRIX case:
        numCols = maximum([numColumns(f), numColumns(g), numColumns(h)])
        fc = _plot3_expand(vec(num2cell(f)), numCols)
        gc = _plot3_expand(vec(num2cell(g)), numCols)
        hc = _plot3_expand(vec(num2cell(h)), numCols)
        newData = Vector{MStruct}(undef, length(fc))
        for k in length(fc):-1:1
            newData[k] = plotData(fc[k], gc[k], hc[k])
        end
    end

    # Remove global plotting options from input arguments.
    lineStyle, pointStyle, jumpStyle, deltaStyle, varargin =
        chebfun_parsePlotStyle(varargin...)

    # Style data.
    pos = 0
    styleData = Any[]
    # Find the location of the next CHEBFUN in the input array:
    while pos < length(varargin) && !(varargin[pos+1] isa AbstractChebfun)
        pos = pos + 1
    end
    if pos > 0
        styleData = varargin[1:pos]
        deleteat!(varargin, 1:pos)
    end

    # Initialise storage:
    lineData = Any[]
    pointData = Any[]
    jumpData = Any[]

    ## Preparation of the data:

    # Loop over the columns:
    for nd in newData
        # Append the data:
        append!(lineData, Any[nd.xLine, nd.yLine, nd.zLine, styleData...])
        append!(pointData, Any[nd.xPoints, nd.yPoints, nd.zPoints, styleData...])
        append!(jumpData, Any[nd.xJumps, nd.yJumps, nd.zJumps, styleData...])
    end

    ## Plotting starts here:

    # Plot the curve
    h1 = _mplot!(ax, lineData...; dim3 = true)
    _mset!(h1, "Marker", "none", lineStyle...)

    # Ensure the plot is held:
    hold(ax, true)

    # Plot the points:
    h2 = _mplot!(ax, pointData...; dim3 = true)
    # Change the style accordingly:
    _mset!(h2, "LineStyle", "none", pointStyle...)

    # Plot the jumps:
    if isempty(jumpData) || _isstr(jumpData[1])
        jumpData = Any[zeros(0, 0), zeros(0, 0), zeros(0, 0)]
    end
    h3 = _mplot!(ax, jumpData...; dim3 = true)
    # Change the style accordingly:
    if isempty(jumpStyle)
        _mset!(h3, "LineStyle", ":", "Marker", "none")
    else
        _mset!(h3, jumpStyle...)
    end

    # Plot the dummy data, which includes both line and point style:
    hDummy = _mplot!(ax, lineData...; dim3 = true)  # See CHEBFUN/PLOT() for details.
    if !isempty(lineStyle) || !isempty(pointStyle)
        _mset!(hDummy, lineStyle..., pointStyle...)
    end

    ## Misc:

    # Return hold state to what it was before:
    if !holdState
        hold(ax, false)
    end

    # We don't want these guys to be included in LEGEND(), so we turn them off.
    _mset!(h1, "handlevisibility", "off")
    _mset!(h2, "handlevisibility", "off")
    _mset!(h3, "handlevisibility", "off")
    # The dummy plot is invisible, but its handle is visible (for LEGEND).
    _mset!(hDummy, "handlevisibility", "on", "visible", "off")

    ax.output = (h1, h2, h3, hDummy)
    return ax
end

function _plot3_expand(f, numCols)
    if length(f) != numCols
        if length(f) == 1
            f = repeat(f, numCols)
        else
            cheb_error("CHEBFUN:CHEBFUN:plot3:expand:dim",
                       "CHEBFUN objects must have the same number of columns.")
        end
    end
    return f
end

"""
    ax = loglog(f, args...)   /   loglog(ax::ChebAxes, f, args...)

Port of @chebfun/loglog.m: as [`Chebfun.plot`](@ref), with logarithmic
x- and y-axes (`ax.props.XScale == ax.props.YScale == "log"`).
"""
loglog(varargin...) = _makie_render(loglog(ChebAxes(), varargin...))
function loglog(ax::ChebAxes, varargin...)
    # Standard chebfun/plot:
    plot(ax, varargin...)
    # Set the XScale and YScale to be logarithmic:
    _axset!(ax, "XScale", "log", "YScale", "log")
    return ax
end

"""
    ax = semilogx(f, args...)   /   semilogx(ax::ChebAxes, f, args...)

Port of @chebfun/semilogx.m: as [`Chebfun.plot`](@ref), with a logarithmic
x-axis.
"""
semilogx(varargin...) = _makie_render(semilogx(ChebAxes(), varargin...))
function semilogx(ax::ChebAxes, varargin...)
    # Standard chebfun/plot:
    plot(ax, varargin...)
    # Set the XScale to be logarithmic:
    _axset!(ax, "XScale", "log")
    return ax
end

"""
    ax = semilogy(f, args...)   /   semilogy(ax::ChebAxes, f, args...)

Port of @chebfun/semilogy.m: as [`Chebfun.plot`](@ref), with a logarithmic
y-axis; y-data of the lines, points and jumps that are only slightly negative
(> -eps*vscale) are replaced by their absolute values.
"""
semilogy(varargin...) = _makie_render(semilogy(ChebAxes(), varargin...))
function semilogy(ax::ChebAxes, varargin...)
    # Standard CHEBFUN/PLOT():
    plot(ax, varargin...)
    h = ax.output[1:3]

    # Find the CHEBFUNS:
    isCheb = [v isa AbstractChebfun for v in varargin]

    # Choose a TOL based on vscale:
    tol = maximum(mmaximum(eps() .* vec([vscale(f);])) for f in varargin[isCheb])

    # Loop over the different plot components:
    for j in eachindex(h)
        # Loop over each line:
        for hk in h[j]
            yData = hk.YData
            if !isempty(yData) && mminimum(vec(yData)) > -tol
                # If it's only a little negative, then take the absolute value:
                hk.YData = abs.(yData)
            end
        end
    end

    # Set the YScale to be logarithmic:
    _axset!(ax, "YScale", "log")
    ax.output = h
    return ax
end
