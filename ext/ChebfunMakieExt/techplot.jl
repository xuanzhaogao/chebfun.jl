# Ports of the plot.m, plot3.m and plotcoeffs.m methods of the lower-level
# classes (@chebtech, @trigtech, @singfun, @classicfun, @deltafun), built on
# their plotData methods.  Each returns the ChebAxes with
# `ax.output = (h1, h2)` (curve and marker lines) or `(h,)` for plotcoeffs.

# ------------------------------------------------------- plot (smoothfun) ---

# Shared body of @chebtech/plot.m and @trigtech/plot.m (the TRIGTECH version
# takes real parts of the data).
function _smoothfun_plot(ax::ChebAxes, f, varargin, isTrig::Bool)
    varargin = collect(Any, varargin)
    # Deal with an empty input:
    if isempty(f)
        ax.output = (_mplot!(ax, zeros(0, 0)),)
        return ax
    end

    # Store the hold state of the current axis:
    holdState = ishold(ax)

    # Get the data for plotting from PLOTDATA():
    T = isTrig ? TrigTech : ChebTech
    if length(varargin) > 0 && varargin[1] isa T
        # Deal with plot(f, g);
        g = varargin[1]
        deleteat!(varargin, 1)
        # We can only plot real against real:
        f = real(f)
        g = real(g)
        # Call PLOTDATA():
        data = plotData(f, g)
    else
        data = plotData(f)
    end

    rp = isTrig ? (x -> real.(x)) : identity

    # Plot the curve:
    if isreal(f)
        h1 = _mplot!(ax, rp(data.xLine), rp(data.yLine), varargin...)
    else
        h1 = _mplot!(ax, data.yLine, varargin...)
    end
    _mset!(h1, "Marker", "none")
    hold(ax, true)

    # Plot the points:
    if isreal(f)
        h2 = _mplot!(ax, rp(data.xPoints), rp(data.yPoints), varargin...)
    else
        h2 = _mplot!(ax, data.yPoints, varargin...)
    end

    # Change the style accordingly:
    _mset!(h2, "LineStyle", "none")
    if all(h -> h.Marker == "none", h2) && length(f) < 257
        _mset!(h2, "Marker", "o")
    end

    # Return hold state to what it was before:
    if !holdState
        hold(ax, false)
    end
    ax.output = (h1, h2)
    return ax
end

"""
    ax = Chebfun.plot([ax,] f::ChebTech, args...)   /   plot(f, g::ChebTech, args...)

Port of @chebtech/plot.m: the CHEBTECH `f` on [-1, 1] (or `g` against `f`),
with markers (`'o'` by default when `length(f) < 257`) at the Chebyshev
points.  `ax.output = (hLine, hPoints)`.  Same for TRIGTECH (@trigtech/plot.m).
"""
plot(ax::ChebAxes, f::ChebTech, varargin...) = _smoothfun_plot(ax, f, varargin, false)
plot(ax::ChebAxes, f::TrigTech, varargin...) = _smoothfun_plot(ax, f, varargin, true)

# Shared body of @chebtech/plot3.m and @trigtech/plot3.m.
function _smoothfun_plot3(ax::ChebAxes, f, g, h, varargin)
    # Deal with an empty input:
    if isempty(f)
        ax.output = (_mplot!(ax, zeros(0, 0)),)
        return ax
    end

    # Store the hold state of the current axis:
    holdState = ishold(ax)

    # We can only plot real data in this way:
    f = real(f)
    g = real(g)
    h = real(h)

    # Get the data for plotting from PLOTDATA():
    data = plotData(f, g, h)

    # Plot the curve:
    h1 = _mplot!(ax, data.xLine, data.yLine, data.zLine; dim3 = true)
    _mset!(h1, "Marker", "none")
    hold(ax, true)

    # Plot the points:
    h2 = _mplot!(ax, data.xPoints, data.yPoints, data.zPoints, varargin...; dim3 = true)

    # Change the style accordingly:
    _mset!(h2, "LineStyle", "none")
    if all(hh -> hh.Marker == "none", h2) && length(f) < 257
        _mset!(h2, "Marker", "o")
    end

    # Return hold state to what it was before:
    if !holdState
        hold(ax, false)
    end
    ax.output = (h1, h2)
    return ax
end

"""
    ax = plot3([ax,] f::ChebTech, g, h, args...)

Port of @chebtech/plot3.m (and @trigtech/plot3.m): the curve `(f, g, h)` in
3-space with markers at the grid points.
"""
plot3(ax::ChebAxes, f::ChebTech, g, h, varargin...) = _smoothfun_plot3(ax, f, g, h, varargin)
plot3(ax::ChebAxes, f::TrigTech, g, h, varargin...) = _smoothfun_plot3(ax, f, g, h, varargin)

# ---------------------------------------------------------- plot (singfun) --

"""
    ax = Chebfun.plot([ax,] f::SingFun, args...)

Port of @singfun/plot.m: as for CHEBTECHs, with y-limits `[-10, 10]`.
"""
function plot(ax::ChebAxes, f::SingFun, varargin...)
    varargin = collect(Any, varargin)
    # Deal with an empty input:
    if isempty(f)
        ax.output = (_mplot!(ax, zeros(0, 0)),)
        return ax
    end

    # Store the hold state of the current axis:
    holdState = ishold(ax)

    # Get the data for plotting from PLOTDATA():
    if length(varargin) > 0 && varargin[1] isa SingFun
        # Deal with plot(f, g);
        g = varargin[1]
        deleteat!(varargin, 1)
        # We can only plot real against real:
        if !isreal(f) || !isreal(g)
            cheb_error("CHEBFUN:SINGFUN:plot:plot", "Functions must be real valued.")
        end
        # Call PLOTDATA():
        data = plotData(f, g)
    else
        data = plotData(f)
    end

    # Plot the curve:
    if isreal(f)
        h1 = _mplot!(ax, data.xLine, data.yLine, varargin...)
    else
        h1 = _mplot!(ax, data.yLine, varargin...)
    end
    _mset!(h1, "Marker", "none")
    hold(ax, true)

    # Plot the points:
    if isreal(f)
        h2 = _mplot!(ax, data.xPoints, data.yPoints, varargin...)
    else
        h2 = _mplot!(ax, data.yPoints, varargin...)
    end

    # Change the style accordingly:
    _mset!(h2, "LineStyle", "none")
    if all(h -> h.Marker == "none", h2) && length(f) < 257
        _mset!(h2, "Marker", "o")
    end

    # Set the y-limits:
    _axset!(ax, "YLim", [-10, 10])

    # Return hold state to what it was before:
    if !holdState
        hold(ax, false)
    end
    ax.output = (h1, h2)
    return ax
end

"""
    ax = plot3([ax,] f::SingFun, g::SingFun, h::SingFun, args...)

Port of @singfun/plot3.m (the functions must be real-valued).
"""
function plot3(ax::ChebAxes, f::SingFun, g, h, varargin...)
    # Deal with an empty input:
    if isempty(f)
        ax.output = (_mplot!(ax, zeros(0, 0)),)
        return ax
    end

    # Store the hold state of the current axis:
    holdState = ishold(ax)

    # Check for complex data:
    isDataReal = isreal(f) && isreal(g) && isreal(h)
    if !isDataReal
        cheb_error("CHEBFUN:SINGFUN:plot3:complex", "Functions must be real-valued.")
    end

    # Get the data for plotting from PLOTDATA():
    data = plotData(f, g, h)

    # Plot the curve:
    h1 = _mplot!(ax, data.xLine, data.yLine, data.zLine; dim3 = true)
    _mset!(h1, "Marker", "none")
    hold(ax, true)

    # Plot the points:
    h2 = _mplot!(ax, data.xPoints, data.yPoints, data.zPoints, varargin...; dim3 = true)

    # Change the style accordingly:
    _mset!(h2, "LineStyle", "none")
    if all(hh -> hh.Marker == "none", h2) && length(f) < 257
        _mset!(h2, "Marker", "o")
    end

    # Return hold state to what it was before:
    if !holdState
        hold(ax, false)
    end
    ax.output = (h1, h2)
    return ax
end

# ------------------------------------------------------- plot (classicfun) --

"""
    ax = Chebfun.plot([ax,] f::ClassicFun, args...)   /   plot(f, g::ClassicFun, ...)

Port of @classicfun/plot.m: the BNDFUN / UNBNDFUN `f` on its domain (or `g`
against `f`), with markers at the grid points, and the axis limits of its
plotData.
"""
function plot(ax::ChebAxes, f::ClassicFun, varargin...)
    varargin = collect(Any, varargin)
    # Deal with an empty input:
    if isempty(f)
        ax.output = (_mplot!(ax, zeros(0, 0)),)
        return ax
    end

    # Store the hold state of the current axis:
    holdState = ishold(ax)

    # Get the data for plotting from PLOTDATA():
    if length(varargin) > 0 && varargin[1] isa ClassicFun
        # Deal with plot(f, g);
        g = varargin[1]
        deleteat!(varargin, 1)
        # We can only plot real against real:
        f = real(f)
        g = real(g)
        # Call PLOTDATA():
        data = copy(plotData(f, g))
    else
        data = copy(plotData(f))
    end

    # Ignore any delta functions:
    data.xDeltas = zeros(0, 0)
    data.yDeltas = zeros(0, 0)

    # Plot the curve:
    if isreal(f)
        h1 = _mplot!(ax, data.xLine, data.yLine, varargin...)
    else
        h1 = _mplot!(ax, data.yLine, varargin...)
    end
    _mset!(h1, "Marker", "none")
    hold(ax, true)

    # Plot the points:
    if isreal(f)
        h2 = _mplot!(ax, data.xPoints, data.yPoints, varargin...)
    else
        h2 = _mplot!(ax, data.yPoints, varargin...)
    end

    # Change the style accordingly:
    _mset!(h2, "LineStyle", "none")
    if all(h -> h.Marker == "none", h2) && length(f) < 257
        _mset!(h2, "Marker", "o")
    end

    # Set the X-limits and the Y-limits:
    _axset!(ax, "xlim", data.xLim)
    _axset!(ax, "ylim", data.yLim)

    # Return hold state to what it was before:
    if !holdState
        hold(ax, false)
    end
    ax.output = (h1, h2)
    return ax
end

"""
    ax = plot3([ax,] f::ClassicFun, g, h, args...)

Port of @classicfun/plot3.m.
"""
function plot3(ax::ChebAxes, f::ClassicFun, g, h, varargin...)
    # Deal with an empty input:
    if isempty(f)
        ax.output = (_mplot!(ax, zeros(0, 0)),)
        return ax
    end

    # Store the hold state of the current axis:
    holdState = ishold(ax)

    # We can only plot real data in this way:
    f = real(f)
    g = real(g)
    h = real(h)

    # Get the data for plotting from PLOTDATA():
    data = plotData(f, g, h)

    # Plot the curve:
    h1 = _mplot!(ax, data.xLine, data.yLine, data.zLine, varargin...; dim3 = true)
    _mset!(h1, "Marker", "none")
    hold(ax, true)

    # Plot the points:
    h2 = _mplot!(ax, data.xPoints, data.yPoints, data.zPoints, varargin...; dim3 = true)

    # Change the style accordingly:
    _mset!(h2, "LineStyle", "none")
    if all(hh -> hh.Marker == "none", h2) && length(f) < 257
        _mset!(h2, "Marker", "o")
    end

    # Return hold state to what it was before:
    if !holdState
        hold(ax, false)
    end
    ax.output = (h1, h2)
    return ax
end

# --------------------------------------------------------- plot (deltafun) --

"""
    ax = Chebfun.plot([ax,] f::DeltaFun, args...)

Port of @deltafun/plot.m: the funPart of `f`, with the delta functions
drawn as vertical lines from 0 to their magnitude, ending in `'^'` (positive)
or `'v'` (negative) markers.
"""
function plot(ax::ChebAxes, f::DeltaFun, varargin...)
    # Deal with an empty input:
    if isempty(f)
        ax.output = (_mplot!(ax, zeros(0, 0)),)
        return ax
    end

    # Store the hold state of the current axis:
    holdState = ishold(ax)

    # Plot the funPart:
    plot(ax, f.funPart, varargin...)
    h1, h2 = ax.output

    # Plot the delta functions:
    if !isempty(f.deltaLoc) && !isempty(f.deltaMag)
        deltaLoc = f.deltaLoc
        deltaMag = f.deltaMag
        hold(ax, true)
        deltaMarker = nothing
        for i in eachindex(deltaLoc)
            _mplot!(ax, [deltaLoc[i], deltaLoc[i]], [0, deltaMag[1, i]], "-")
            if deltaMag[1, i] > 0
                deltaMarker = "^"
            elseif deltaMag[1, i] < 0
                deltaMarker = "v"
            end
            deltaMarker === nothing && cheb_error("MATLAB:UndefinedFunction",
                                                  "Undefined variable deltaMarker.")
            _mplot!(ax, deltaLoc[i], deltaMag[1, i], deltaMarker, "MarkerFaceColor", "b")
        end
    end

    # Reset the hold state:
    hold(ax, holdState)
    ax.output = (h1, h2)
    return ax
end

# ---------------------------------------------------------------- plotcoeffs --

"""
    ax = plotcoeffs([ax,] f::ChebTech, args...)

Port of @chebtech/plotcoeffs.m: the absolute values of the Chebyshev
coefficients of `f` on a semilogy scale (one curve per column), with
`'.'` markers unless a LineSpec is given.  Options: `"loglog"` (logarithmic
x-axis), `"barplot"` (bar-like curves), `"domain", dom` (ignored here) and
`"markersize", ms` (default `2.5 + 50/sqrt(n+8)`).  `ax.output = (h,)`.
"""
function plotcoeffs(ax::ChebAxes, f::ChebTech, varargin...)
    # Deal with an empty input:
    if isempty(f)
        ax.output = (_mplot!(ax, zeros(0, 0)),)
        return ax
    end

    # Set defaults:
    loglogPlot = false
    doBar = false
    domain = [-1, 1]
    ms = NaN

    # Copy input arguments:
    args = collect(Any, varargin)

    # Check inputs for 'loglog' or 'barplot' or 'domain' or 'markersize'
    j = 1
    while j <= length(args)
        if _mstrcmpi(args[j], "loglog")
            loglogPlot = true
            deleteat!(args, j)
        elseif _mstrcmpi(args[j], "barplot")
            doBar = true
            deleteat!(args, j)
        elseif _mstrcmpi(args[j], "domain")
            domain = args[j+1]
            deleteat!(args, j:j+1)
        elseif _mstrcmpi(args[j], "markersize")
            ms = args[j+1]
            deleteat!(args, j:j+1)
        else
            j = j + 1
        end
    end

    # Store the hold state of the current axis:
    holdState = ishold(ax)

    # The coefficients and vertical scale:
    absCoeffs = abs.(f.coeffs)
    vscl = vec([vscale(f);])

    # Add a tiny amount to zeros to make plots look nicer:
    if all(vscl .> 0)
        if doBar
            absCoeffs[absCoeffs .< minimum(eps() .* vscl) / 100] .= 0
        end
    else
        # Add eps for zero CHEBTECHs:
        absCoeffs = absCoeffs .+ eps()
    end

    # Get the size:
    n, m = size(absCoeffs)

    xx = collect(0.0:1:n-1)
    yy = absCoeffs
    if doBar
        xx, yy = _plotcoeffs_padData(xx, yy)
    end

    # Plot the coefficients:
    if isnan(ms)
        NN = length(xx)
        ms = 2.5 + 50 / sqrt(NN + 8)
    end
    linetype_specified = mod(length(args), 2) == 1
    if linetype_specified
        h = _msemilogy!(ax, xx, yy, args[1], "markersize", ms, args[2:end]...)
        _plotcoeffs_warnNoLines(h, yy)
    else
        h = _msemilogy!(ax, xx, yy, ".", "markersize", ms, args...)
    end
    hold(ax, true)

    # Do a loglog plot:
    if loglogPlot
        _axset!(ax, "XScale", "log")
    end

    # Return hold state to what it was before:
    if !holdState
        hold(ax, false)
    end

    # Adjust xLim:
    xLim = get(ax, "xlim")
    _axset!(ax, "xLim", [min(xLim[1], 0), max(xLim[2], n)])

    # Add title and labels
    _mtitle!(ax, "Chebyshev coefficients")
    _mxlabel!(ax, "Degree of Chebyshev polynomial")
    _mylabel!(ax, "Magnitude of coefficient")

    # By default, set grid on
    _mgrid!(ax, "on")

    ax.output = (h,)
    return ax
end

# The 'No lines will appear' warning of plotcoeffs.m.
function _plotcoeffs_warnNoLines(h, yy)
    warningFlag = all(hh -> hh.Marker == "none", h)
    if warningFlag
        diffVec = findall(!=(0), vec(yy))
        if length(diffVec) > 1
            if minimum(Base.diff(diffVec)) >= 2
                cheb_warn("CHEBFUN:plotcoeffs",
                          "No lines will appear because of zero values. Use '.' or '.-' instead.")
            end
        end
    end
end

# Pad the x and y data to make a bar plot.
function _plotcoeffs_padData(x, y)
    x = vec(x)
    xx = permutedims(hcat(x .+ 0.5, x .- 0.5, x .- 0.5))
    xx[xx .< 0] .= 0
    xx = vec(xx)

    y = _pmat(y)
    n, m = size(y)
    nans = fill(NaN, n)
    yy = zeros(3 * n, m)
    for k in 1:m
        yk = y[:, k]
        yk = permutedims(hcat(yk, yk, nans))
        yy[:, k] = vec(yk)
    end
    return xx, yy
end

"""
    ax = plotcoeffs([ax,] f::TrigTech, args...)

Port of @trigtech/plotcoeffs.m: the absolute values of the Fourier
coefficients against the (normalized) wave number on a semilogy scale; with
`"loglog"`, the positive and negative wave numbers are folded onto
`|wave number| + 1` on log-log axes.  `"domain", dom` scales the wave numbers
by `2*pi/diff(dom)`.
"""
function plotcoeffs(ax::ChebAxes, f::TrigTech, varargin...)
    # Deal with an empty input:
    if isempty(f)
        ax.output = (_mplot!(ax, zeros(0, 0)),)
        return ax
    end

    # Set defaults:
    loglogPlot = false
    domain = [-1.0, 1.0]
    ms = NaN

    # Copy input arguments:
    args = collect(Any, varargin)

    # Check inputs for 'loglog', 'domain', or 'markersize'.
    j = 1
    while j <= length(args)
        if _mstrcmpi(args[j], "loglog")
            loglogPlot = true
            deleteat!(args, j)
        elseif _mstrcmpi(args[j], "domain")
            domain = Float64.(vec(collect(args[j+1])))
            deleteat!(args, j:j+1)
        elseif _mstrcmpi(args[j], "markersize")
            ms = args[j+1]
            deleteat!(args, j:j+1)
        else
            j = j + 1
        end
    end

    # Store the hold state of the current axis:
    holdState = ishold(ax)

    # The coefficients:
    absCoeffs = abs.(f.coeffs)

    # Get the size:
    n, m = size(absCoeffs)

    isEven = mod(n, 2) == 0
    if isEven
        coeffIndex = collect(-n/2:n/2-1)
    else
        coeffIndex = collect(-(n-1)/2:(n-1)/2)
    end

    # Add a tiny amount to zeros to make plots look nicer:
    if all(vec([vscale(f);]) .== 0)
        # Add eps for zero TRIGTECHs:
        absCoeffs = absCoeffs .+ eps()
    end

    # Plot the coefficients:
    if isnan(ms)
        NN = length(coeffIndex)
        ms = 2.5 + 50 / sqrt(NN + 8)
    end

    linetype_specified = mod(length(args), 2) == 1

    if !loglogPlot
        normalizedWaveNumber = coeffIndex .* (2 * pi) ./ (domain[end] - domain[1])
        if linetype_specified
            h = _msemilogy!(ax, normalizedWaveNumber, absCoeffs, args[1], "markersize", ms,
                            args[2:end]...)
            _plotcoeffs_warnNoLines(h, absCoeffs)
        else
            h = _msemilogy!(ax, normalizedWaveNumber, absCoeffs, ".", "markersize", ms, args...)
        end

        # Set the x-limits:
        if !holdState
            xl = min(normalizedWaveNumber[1], -1)
            _axset!(ax, "XLim", [xl, -xl])
        end
        xlabelStr = "Wave number"
    else
        if isEven
            cPos = absCoeffs[n÷2+1:n, :]
            cNeg = absCoeffs[n÷2+1:-1:1, :]
        else
            cPos = absCoeffs[(n+1)÷2:n, :]
            cNeg = absCoeffs[(n+1)÷2:-1:1, :]
        end
        coeffIndexPos = collect(1.0:size(cPos, 1))
        coeffIndexNeg = collect(1.0:size(cNeg, 1))
        waveNumber = [coeffIndexPos; NaN; coeffIndexNeg]
        normalizedWaveNumber = waveNumber .* (2 * pi) ./ (domain[end] - domain[1])

        if linetype_specified
            h = _msemilogy!(ax, normalizedWaveNumber, [cPos; fill(NaN, 1, m); cNeg], args[1],
                            "markersize", ms, args[2:end]...)
        else
            h = _msemilogy!(ax, normalizedWaveNumber, [cPos; fill(NaN, 1, m); cNeg], ".",
                            "markersize", ms, args...)
        end

        xlabelStr = "|Normalized wave number|+1"
    end

    # Add title and labels
    _mtitle!(ax, "Fourier coefficients")
    _mxlabel!(ax, xlabelStr)
    _mylabel!(ax, "Magnitude of coefficient")

    # By default, set grid on
    _mgrid!(ax, "on")

    # Return hold state to what it was before:
    if !holdState
        hold(ax, false)
    end

    ax.output = (h,)
    return ax
end

"""Port of @singfun/plotcoeffs.m: the coefficients of the smooth part."""
function plotcoeffs(ax::ChebAxes, f::SingFun, varargin...)
    if isempty(f)
        ax.output = (_mplot!(ax, zeros(0, 0)),)
        return ax
    end
    return plotcoeffs(ax, f.smoothPart, varargin...)
end

"""Port of @classicfun/plotcoeffs.m: the coefficients of the onefun."""
function plotcoeffs(ax::ChebAxes, f::ClassicFun, varargin...)
    if isempty(f)
        ax.output = (_mplot!(ax, zeros(0, 0)),)
        return ax
    end
    return plotcoeffs(ax, f.onefun, varargin...)
end

"""Port of @deltafun/plotcoeffs.m: the coefficients of the funPart."""
function plotcoeffs(ax::ChebAxes, f::DeltaFun, varargin...)
    if isempty(f)
        ax.output = (_mplot!(ax, zeros(0, 0)),)
        return ax
    end
    return plotcoeffs(ax, f.funPart, varargin...)
end

"""
    ax = plotcoeffs([ax,] f::ChebFun, args...)

Port of @chebfun/plotcoeffs.m: the absolute values of the coefficients of
each FUN of each column of `f` on a semilogy scale (Chebyshev coefficients,
or Fourier coefficients for periodic chebfuns), `'.'` markers by default.
`plotcoeffs(f, S)` takes a LineSpec `S` and further plotting options;
`"loglog"` gives a log-log scale; a colour may be given in `S` or with
`"color", c`.  `ax.output = (h,)`, the vector of line objects.
"""
function plotcoeffs(ax::ChebAxes, f::AbstractChebfun, varargin...)
    varargin = collect(Any, varargin)
    nargin = 1 + length(varargin)
    # Deal with an empty input:
    if isempty(f)
        ax.output = (_mplot!(ax, zeros(0, 0)),)
        return ax
    end

    f1 = _plotcolumn(f, 1)
    dom = f1.domain[[1, end]]

    # We can only plot the coefficients of one CHEBFUN at a time:
    if any(v -> v isa AbstractChebfun, varargin)
        cheb_error("CHEBFUN:CHEBFUN:plotcoeffs:multipleChebfuns",
                   "Calls of the form PLOTCOEFFS(F, 'b',  G, 'r') are not supported.")
    end

    # Store the hold state of the current axis:
    holdState = ishold(ax)

    # Grab some colours:
    col = nothing
    if nargin > 1 && _isstr(varargin[1]) && length(_mstr(varargin[1])) < 4
        # (Note. LineStyle definitions have at most 4 characters. Other plotting
        # parameters have more than characters.)
        cs = [m.match for m in eachmatch(r"[bgrcmykw]", _mstr(varargin[1]))]
        if length(cs) > 1
            cheb_error("CHEBFUN:plotcoeffs:color", "Error in color/linetype argument.")
        elseif !isempty(cs)
            col = String(cs[1])
        end
    end
    if col === nothing
        colIdx = findall(arg -> _isstr(arg) && occursin("color", _mstr(arg)), varargin)
        if !isempty(colIdx)
            col = varargin[colIdx[1]+1]
            deleteat!(varargin, colIdx[1] .+ (0:1))
        else
            col = repeat(_MATLAB_COLORORDER, cld(numColumns(f), 7), 1)
        end
    end

    # Deal with 'LogLog' and input:
    doLogLog = any(s -> _mstrcmpi(s, "loglog"), varargin)

    # Convert to a cell array for easy handling:
    fc = vec(mat2cell(f))

    # Initialise the output:
    h = MStruct[]

    # Loop over the columns in a quasimatrix:
    for k in eachindex(fc)
        # Colours for this columns:
        if col isa AbstractMatrix
            colk = col[k, :]
        else
            colk = col
        end
        # Call the column version:
        append!(h, _plotcoeffs_columnPlotCoeffs(ax, fc[k], colk, varargin..., "domain", dom))
    end

    # Return hold state to what it was before:
    if !holdState
        hold(ax, false)
    end

    # Set xScale to logarithmic if requested:
    if doLogLog
        _axset!(ax, "xScale", "Log")
    end

    ax.output = (h,)
    return ax
end

function _plotcoeffs_columnPlotCoeffs(ax::ChebAxes, f::ChebFun, col, varargin...)
    numFuns = length(f.funs)

    # Initialise handle storage:
    h = MStruct[]

    # Call plotcoeffs at the tech level:
    for j in 1:numFuns
        plotcoeffs(ax, f.funs[j], varargin..., "color", col)
        append!(h, ax.output[1])
        hold(ax, true)
    end
    return h
end

"""
    ax = chebpolyplot(f, args...)

Port of chebpolyplot.m (deprecated): calls [`plotcoeffs`](@ref).
"""
function chebpolyplot(varargin...)
    cheb_warn("CHEBFUN:chebpolyplot:deprecated",
              "CHEBPOLYPLOT is deprecated. Please use PLOTCOEFFS instead.")
    warning_off("CHEBFUN:chebpolyplot:deprecated")
    return plotcoeffs(varargin...)
end

# Without an axes: draw into a new ChebAxes.
plotcoeffs(f, varargin...) = _makie_render(plotcoeffs(ChebAxes(), f, varargin...))
plotcoeffs(ax::ChebAxes, f, varargin...) =
    throw(MethodError(plotcoeffs, (ax, f, varargin...)))
plot3(ax::ChebAxes, f, g, h, varargin...) =
    throw(MethodError(plot3, (ax, f, g, h, varargin...)))
