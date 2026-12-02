# Ports of @chebfun/comet.m, comet3.m, fill.m, spy.m, sound.m, movie.m,
# arrowplot.m, plotregion.m, chebellipseplot.m.

# Generic forms without an axes (a new ChebAxes is used), guarded against
# infinite recursion for unsupported argument types.
for fn in (:comet, :comet3, :spy, :arrowplot, :plotregion, :chebellipseplot)
    @eval begin
        $fn(f, varargin...) = $fn(ChebAxes(), f, varargin...)
        $fn(ax::ChebAxes, f, varargin...) = throw(MethodError($fn, (ax, f, varargin...)))
    end
end

"""
    ax = comet([ax,] f)   /   comet([ax,] f, g)

Port of @chebfun/comet.m: comet plot of the CHEBFUN `f` (or of `g` against
`f`).  MATLAB animates a comet along the curve; the data recorded here are
the final state of the animation (built-in `comet(x, y, 0)` on the plotData
line data): a head marker at the end of the curve, the comet body, and the
whole curve (`"animatedline"` objects), with the axis limits fixed to the
data range.
"""
function comet(ax::ChebAxes, f::AbstractChebfun, g = nothing, ignored = nothing)
    if g === nothing    # COMET(F)
        data = plotData(f)
    else                # COMET(F, G)
        if ignored !== nothing
            cheb_warn("CHEBFUN:CHEBFUN:comet:nargin",
                      "Third input to @CHEBFUN/COMET() is ignored.")
        end
        data = plotData(f, g)
    end
    hs = _mcomet!(ax, data.xLine, data.yLine, nothing, 0)
    ax.output = (hs,)
    return ax
end

"""
    ax = comet3([ax,] f, g, h)   /   comet3([ax,] F)

Port of @chebfun/comet3.m: three-dimensional comet plot of the CHEBFUNs
`f`, `g`, `h` (or of the three columns of `F`); final state of the
animation, as for [`comet`](@ref).
"""
function comet3(ax::ChebAxes, f::AbstractChebfun, g = nothing, h = nothing, ignored = nothing)
    if g === nothing && numColumns(f) == 3
        # Case of a single quasimatrix input:
        f1 = extractColumns(f, 1)
        f2 = extractColumns(f, 2)
        f3 = extractColumns(f, 3)
        return comet3(ax, f1, f2, f3)
    end
    if ignored !== nothing
        cheb_warn("CHEBFUN:CHEBFUN:comet3:nargin",
                  "Fourth input to @CHEBFUN/COMET() is ignored.")
    end
    data = plotData(_asChebFun(f), _asChebFun(g), _asChebFun(h))
    hs = _mcomet!(ax, data.xLine, data.yLine, data.zLine, 0)
    ax.output = (hs,)
    return ax
end

"""
    ax = fill([ax,] f, g, c, ...)

Port of @chebfun/fill.m: filled 2-D region bounded by the curve `(f, g)`
(CHEBFUNs or array-valued CHEBFUNs, one region per column), with colour `c`
(a colour character or an RGB triple).  Several `f, g, c` triples and
patch name-value pairs may be given. Numeric coordinate triples can be
mixed with CHEBFUN coordinate triples. `ax.output = (h,)`, the patch objects.
"""
function fill(ax::ChebAxes, x, y, c, args...)
    varargin = Any[x, y, c, args...]
    k = 1

    # Get discrete data from PLOTDATA():
    while k < length(varargin) - 1
        if varargin[k] isa AbstractChebfun
            if numel(varargin[k]) > 1 || numel(varargin[k+1]) > 1
                cheb_error("CHEBFUN:CHEBFUN:fill:quasi",
                           "FILL does not support quasimatrices.")
            end
            # Call plotData():
            data = plotData(varargin[k], varargin[k+1])
            # Remove NaNs (arising from interior breakpoints):
            xLine = _pmat(data.xLine)
            idx = .!vec(any(isnan.(xLine); dims = 2))
            varargin[k] = xLine[idx, :]
            varargin[k+1] = _pmat(data.yLine)[idx, :]
            k = k + 1
        end
        k = k + 1
    end

    if any(v -> v isa AbstractChebfun, varargin)
        cheb_error("CHEBFUN:CHEBFUN:fill:oops", "Unrecognised input sequence.")
    end

    # Call the built in FILL():
    h = _mfill!(ax, varargin...)
    ax.output = (h,)
    return ax
end

# Preserve Base allocation for the positional dimensions that overlap plotting.
const _chebfun_fill_dim = Union{Integer,AbstractUnitRange}
fill(ax::ChebAxes, dims::_chebfun_fill_dim...) = fill(ax, dims)

function fill(x::Union{Number,AbstractArray}, d1::_chebfun_fill_dim, d2::_chebfun_fill_dim,
              d3::_chebfun_fill_dim, d4::_chebfun_fill_dim, d5::_chebfun_fill_dim,
              dims::_chebfun_fill_dim...)
    return fill(x, (d1, d2, d3, d4, d5, dims...))
end

fill(f::AbstractChebfun, g::AbstractChebfun, c, varargin...) =
    fill(ChebAxes(), f, g, c, varargin...)

# A numeric first polygon requires at least one more triple for Chebfun dispatch.
function fill(x::Union{Number,AbstractArray}, y::Union{Number,AbstractArray}, c,
              x2, y2, c2, args...)
    varargin = (x, y, c, x2, y2, c2, args...)
    any(arg -> arg isa AbstractChebfun, varargin) || throw(MethodError(fill, varargin))
    return fill(ChebAxes(), varargin...)
end

"""
    ax = spy([ax,] A)   /   spy([ax,] A, linespec)

Port of @chebfun/spy.m: a visualisation of the CHEBFUN (or quasimatrix) `A`:
one vertical line per column, with gaps at the breakpoints.  With a marker in
`linespec`, the roots of each column are marked.  Not exported (Plots.jl
exports `spy`): use `Chebfun.spy`.
"""
function spy(ax::ChebAxes, A::AbstractChebfun, varargin...)
    nargin = 1 + length(varargin)
    hold(ax, false)

    # Grab the domain:
    d = domain(A)
    a = d[1]
    b = d[end]
    if isinf(a)
        a = -1e16
    end
    if isinf(b)
        b = 1e16
    end
    scl = (b - a) / 100
    ee = [-scl; NaN; scl]

    isTransposed = _plotcolumn(A, 1).isTransposed
    numCols = numColumns(A)

    # Loop over the columns:
    for j in 1:numCols
        Aj = extractColumns(A, j)
        Aj = _asChebFun(Aj)
        domj = Aj.domain
        ss = repeat(reshape(domj, 1, :), 3, 1) .+ repeat(ee, 1, length(domj))
        ss = vec(ss)
        ss = ss[setdiff(1:length(ss), [2, 3, length(ss) - 1, length(ss)])]
        ss[[1, end]] = [a, b]
        jj = fill(Float64(j), length(ss))
        if isTransposed
            jj, ss = ss, jj
        end
        if nargin > 1
            linespec = varargin[1]
        else
            linespec = ""
        end
        # (MATLAB: regexp(linespec, {'.-', 'o', 'x', '+', '*', 's', 'd', 'v',
        # '^', '<', '>', 'p', 'h'}); '^' never matches.)
        ls = _isstr(linespec) ? _mstr(linespec) : ""
        hasMark = occursin(r".-", ls) || any(c -> c in "ox+*sdv<>ph", ls)
        matlab_blue = [0, 0.45, 0.74]
        if hasMark
            # This allows the zero structure of a quasimatrix to be plotted
            rts = roots(Aj)
            rts = vec(rts isa AbstractArray ? rts : [rts])
            rj = fill(Float64(j), length(rts))
            _mplot!(ax, jj, ss, varargin..., "markersize", eps(), "color", matlab_blue)
            hold(ax, true)
            _mplot!(ax, rj, rts, varargin..., "linestyle", "none")
        else
            if nargin > 1
                _mplot!(ax, jj, ss, varargin...)
            else
                _mplot!(ax, jj, ss, "color", matlab_blue)
            end
            hold(ax, true)
        end
    end

    # Tidy the axes, etc.:
    if !isTransposed
        # Switch the plot direction:
        _axset!(ax, "ytick", [a, b], "ydir", "reverse")
        # Add some ticks:
        if numCols < 10
            _axset!(ax, "xtick", collect(1.0:numCols))
        else
            _axset!(ax, "xtick", [1.0, numCols])
        end
        # Adjust the plot ratio:
        _axset!(ax, "XLim", [0, numCols + 1], "YLim", [a, b])
        ar = copy(ax.props.PlotBoxAspectRatio)
        ar[1] = 0.5 * ar[1]
        _axset!(ax, "PlotBoxAspectRatio", ar)
    else
        # Switch the plot direction:
        _axset!(ax, "xtick", [a, b], "ydir", "reverse")
        # Add some ticks:
        if numCols < 10
            _axset!(ax, "ytick", collect(1.0:numCols))
        else
            _axset!(ax, "ytick", [1.0, numCols])
        end
        # Adjust the plot ratio:
        _axset!(ax, "XLim", [a, b], "YLim", [0, numCols + 1])
        ar = copy(ax.props.PlotBoxAspectRatio)
        ar[2] = 0.4 * ar[2]
        _axset!(ax, "PlotBoxAspectRatio", ar)
    end
    hold(ax, false)
    ax.output = ()
    return ax
end

"""
    y, Fs = sound(f)   /   sound(f, Fs)

Port of @chebfun/sound.m: MATLAB plays the CHEBFUN `f` as a sound, sampled at
`(b-a)*8192` equispaced points of its domain `[a, b]`.  Julia has no built-in
audio player: the samples `y` and the sampling rate `Fs` (8192 unless given)
are returned instead.
"""
function sound(f::AbstractChebfun, varargin...)
    if numColumns(f) > 1
        cheb_error("CHEBFUN:CHEBFUN:sound:quasi",
                   "CHEBFUN/SOUND() is not defined for array-valued CHEBFUN objects")
    end
    if isempty(f)
        f = chebfun(0)
    end
    d = domain(f)
    a = d[1]
    b = d[end]
    Fs = 8192
    n = (b - a) * Fs
    x = linspace(a, b, floor(Int, n))
    y = vec(feval(f, x))
    if length(varargin) > 0
        return y, varargin[1]
    else
        return y, Fs
    end
end

"""
    frames = movie(F, args...)   /   movie(F, t, args...)

Port of @chebfun/movie.m: MATLAB animates the columns of the quasimatrix
`F`; here the frames are returned as a vector of `ChebAxes` (one PLOT of each
column).  `t` gives a time per column (title `'Time = %#5.3g'`).  Options
`"xlim"` (default: the domain), `"ylim"`, `"xlabel"`, `"ylabel"`,
`"timefmt"` (a Printf format), `"pause"` and `"figure"` (ignored); any
other name-value pair is passed to PLOT.  With Plots.jl:
`@animate for ax in movie(F); plot(ax); end`.
"""
function movie(F::AbstractChebfun, varargin...)
    varargin = collect(Any, varargin)
    nargin = 1 + length(varargin)
    if _plotcolumn(F, 1).isTransposed
        # Force column quasimatrix:
        F = transpose(F)
    end

    # Look for a time vector.
    t = nothing
    if nargin > 1 && _isnumarg(varargin[1])
        t = vec(collect(varargin[1]))
        deleteat!(varargin, 1)
    end

    ncols = numColumns(F)
    # Catch a potential error.
    if t !== nothing && !isempty(t) && length(t) != ncols
        cheb_error("CHEBFUN:CHEBFUN:movie:timesize",
                   "Length of the time vector must equal the finite size of the quasimatrix.")
    end

    # Default options.
    d = domain(F)
    opt = Dict{String,Any}("xlim" => [d[1], d[2]], "ylim" => "auto", "pause" => 0,
                           "timefmt" => "", "figure" => nothing, "xlabel" => "",
                           "ylabel" => "")
    if t !== nothing && !isempty(t)
        opt["timefmt"] = "Time = %#5.3g"
    end

    # Parse options (must come as prop/value pairs).
    k = 1
    plotargs = Any[]
    while k < length(varargin)
        key = lowercase(_mstr(varargin[k]))
        if key in ("xlim", "ylim", "pause", "timefmt", "figure", "xlabel", "ylabel")
            opt[key] = varargin[k+1]
        else
            append!(plotargs, varargin[k:k+1])
        end
        k = k + 2
    end

    # Convert to a cell array for convenience:
    Fc = vec(cheb2cell(F))

    # Plotting loop.
    M = ChebAxes[]
    for n in eachindex(Fc)
        ax = ChebAxes()
        plot(ax, Fc[n], plotargs...)
        _axset!(ax, "XLim", opt["xlim"])
        if _mstrcmpi(opt["ylim"], "auto")
            ax.props.YLimMode = "auto"
        else
            _axset!(ax, "YLim", opt["ylim"])
        end
        _mxlabel!(ax, opt["xlabel"])
        _mylabel!(ax, opt["ylabel"])
        if !isempty(opt["timefmt"])  # will there be a title?
            fmt = Printf.Format(_mstr(opt["timefmt"]))
            if t === nothing || isempty(t)
                tstr = Printf.format(fmt, n)
            else
                tstr = Printf.format(fmt, t[n])
            end
            _mtitle!(ax, tstr)
        end
        push!(M, ax)
    end
    return M
end

"""
    ax = arrowplot([ax,] f, g, args...)   /   arrowplot([ax,] h, args...)

Port of @chebfun/arrowplot.m: the curve `(f, g)` (real CHEBFUNs) or
`(real(h), imag(h))` (complex CHEBFUN) with an arrowhead at the end
(`"multi", n`: `n` arrowheads along the curve).  `"markersize"` sets the
arrowhead size (default 6), `"ystretch"` scales the slope of the arrowheads.
The arrows are `"arrowshape"` objects with `Position = [x, y, dx, dy]`.
`ax.output = ([lines; arrows],)`.
"""
function arrowplot(ax::ChebAxes, f::AbstractChebfun, varargin...)
    varargin = collect(Any, varargin)
    nargin = 1 + length(varargin)

    # Parse arguments. If first input argument is a real CHEBFUN, next parameter
    # must a CHEBFUN as well. If first input parameter is a complex CHEBFUN, rest of
    # arguments must be options for the plot.
    if isreal(f)
        nargin > 1 || cheb_error("CHEBFUN:CHEBFUN:arrowplot:nargin",
                                 "Arrowplot expects two real valued CHEBFUNs, or a complex CHEBFUN as arguments")
        g = varargin[1]
        deleteat!(varargin, 1)
        f = f + im * g
    end

    # Did the user pass in ystretch argument?
    findStretch = findfirst(v -> _isstr(v) && _mstr(v) == "ystretch", varargin)
    if findStretch !== nothing
        ystretch = varargin[findStretch+1]
        deleteat!(varargin, findStretch:findStretch+1)
    else
        ystretch = 1
    end

    # Did the user pass a markersize argument?
    findMS = findfirst(v -> _mstrcmpi(v, "markersize"), varargin)
    if findMS !== nothing
        markerSize = varargin[findMS+1]
        deleteat!(varargin, findMS:findMS+1)
    else
        markerSize = 6
    end

    # Did the user pass a multi-head argument?
    findMulti = findfirst(v -> _mstrcmpi(v, "multi"), varargin)
    if findMulti !== nothing
        numArrows = Int(varargin[findMulti+1])
        deleteat!(varargin, findMulti:findMulti+1)
    else
        numArrows = 1
    end

    # Evaluate the derivative of input CHEBFUNs to get slope information
    fp = diff(f)

    # Get domain information, and evaluate functions and derivatives at the
    # correct point(s):
    fdom = domain(f)
    evalPts = linspace(fdom[1], fdom[end], numArrows + 1)
    evalPts = evalPts[2:end]

    # Eval at the points (MATLAB: a 1 x (numArrows*numColumns) row, the
    # values of the columns one after the other)
    fPts = vec(feval(f, evalPts))
    fpPts = complex.(vec(feval(fp, evalPts)))

    # Normalise the slopes
    nPts = length(fpPts)
    for aCounter in 1:nPts
        if abs(fpPts[aCounter]) != 0
            fpPts[aCounter] = 0.001 * fpPts[aCounter] / abs(fpPts[aCounter])
        end
    end

    # Plot the complex valued CHEBFUNs (a real f only arises for g == 0).
    if isreal(f)
        plot(ax, f, 0 * f, varargin...)
    else
        plot(ax, f, varargin...)
    end
    pp = ax.output[1]

    # Loop through the pieces, and plot arrows at the points requested. Don't
    # plot any arrows in the case where the CHEBFUN column is a zero chebfun:
    isz = vec([iszero(f);])
    h = MStruct[]
    for aCounter in 1:nPts
        col = ceil(Int, aCounter / numArrows)
        if !isz[col]
            ha = _marrow!(ax, "position", [real(fPts[aCounter]), imag(fPts[aCounter]),
                                           real(fpPts[aCounter]),
                                           ystretch * imag(fpPts[aCounter])],
                          "HeadLength", markerSize, "HeadWidth", markerSize,
                          "Color", pp[col].Color, "Visible", "on", varargin...)
            ha._ColorIndex = pp[col]._ColorIndex
            push!(h, ha)
        end
    end

    ax.output = ([pp; h],)
    return ax
end

"""
    ax = plotregion([ax,] u, args...)

Port of @chebfun/plotregion.m: the estimated regions of analyticity of the
pieces of `u` (Chebyshev ellipses with foci at the ends of each interval, or
strips for periodic chebfuns), plus the interval with ticks at the
breakpoints.  `plotregion(u, ep)`, `plotregion(u, k)`, `plotregion(u, ep, k)`
choose the tolerance and the pieces; `"numpts", N`, `"legends", 0` and
plotting options are accepted.  `ax.output = (h,)`.
"""
function plotregion(ax::ChebAxes, u::AbstractChebfun, varargin...)
    if numColumns(u) > 1
        cheb_error("CHEBFUN:CHEBFUN:plotregion:quasi",
                   "CHEBELLPISEPLOT does not support array-valued CHEBFUN objects or quasimatries.")
    end

    if isempty(u)
        h = _mplot!(ax, zeros(0, 0))
        ax.output = (h,)
        return ax
    end
    u = _asChebFun(u)

    # Simplify first:
    u = simplify(u)

    # Parse the inputs.
    k, ee, numpts, legends, args = _plotregion_parseInputs(varargin...)
    if isnan(ee)
        ee = eps()
    end
    lineStyle, pointStyle, jumpStyle, deltaStyle, args = chebfun_parsePlotStyle(args...)

    # If k==0 (as by default), we will plot all funs.
    if k == 0
        k = collect(1:length(u.funs))
    end
    k = vec([k;])

    # Transpose U properly.
    if u.isTransposed
        u = adjoint(u)
    end

    # Error if index exceeds dimensions.
    if any(k .> length(u.funs))
        cheb_error("CHEBFUN:CHEBFUN:plotregion:outOfBounds",
                   @sprintf("Input chebfun has only %d pieces", length(u.funs)))
    end

    # A cell array of ellipse coordinates to be plotted.
    UK = Any[]
    AUX = Any[]
    xl = Float64[]
    yl = Float64[]
    for j in k
        uk = u.funs[Int(j)]
        endsk = uk.domain
        if any(isinf, endsk)
            cheb_error("CHEBFUN:CHEBFUN:plotregion:unboundedDomain",
                       "Plot of analyticity region is not supported for function onunbounded domain.")
        end
        data = plotregionData(uk, ee, numpts)
        ek = 0.5 * sum(endsk) .+ 0.5 * (endsk[2] - endsk[1]) .* data.boundary
        append!(UK, Any[real.(ek), imag.(ek), args...])  # Add the variable args.
        au = 0.5 * sum(endsk) .+ 0.5 * (endsk[2] - endsk[1]) .* data.auxiliary
        append!(AUX, Any[real.(au), imag.(au)])
        append!(xl, 0.5 * sum(endsk) .+ 0.5 * (endsk[2] - endsk[1]) .* vec(data.xlim))
        append!(yl, 0.5 * (endsk[2] - endsk[1]) .* vec(data.ylim))
    end
    xl = [minimum(xl), maximum(xl)]
    yl = [minimum(yl), maximum(yl)]

    holdState = ishold(ax)

    # Plot the ellipses.
    h = _mplot!(ax, UK..., lineStyle...)
    cl = [hh.Color for hh in h]
    hold(ax, true)

    # Plot the auxiliary lines:
    j = 0
    for jj in eachindex(cl)
        j = jj
        hh = _mplot!(ax, AUX[2*(jj-1)+1], AUX[2*(jj-1)+2], ":")
        _mset!(hh, "Color", cl[jj])
        for x in hh
            x._ColorIndex = h[jj]._ColorIndex
        end
    end

    # Add the legend.
    if legends != 0 && j > 1
        ax.props.Legend = [string(Int(v)) for v in k]
    end

    # Plot the interval (with ticks).
    dom = u.domain
    h2 = _mplot!(ax, dom, 0 .* dom, args..., lineStyle..., pointStyle...)
    _mset!(h2, "color", [0, 0, 0], "marker", "+", "LineStyle", "-")
    h = [h; h2]

    _axset!(ax, "XLim", xl)
    _axset!(ax, "YLim", yl)

    if !holdState
        hold(ax, false)
    end

    ax.output = (h,)
    return ax
end

function _plotregion_parseInputs(varargin...)
    varargin = collect(Any, varargin)
    nargin = length(varargin)
    # Default options
    k = 0                  # plot all funs by default
    ee = NaN               # Default EPS
    numpts = 101           # Number of points in plots
    legends = 1            # Display legends?
    isPosInt = v -> all(abs.(mround(v)) .== v)

    # Sort out the inputs.
    if nargin >= 1
        # Check arguments for EPS and K, if they exist.
        v1 = varargin[1]
        if _isnumarg(v1)
            if all(v1 .== 1)
                k = v1
            else
                length(varargin) >= 2 ||
                    cheb_error("MATLAB:badsubscript", "Index exceeds the number of array elements.")
                if isPosInt(v1) && !_isnumarg(varargin[2])
                    k = v1
                elseif _isnumarg(varargin[2])
                    ee = v1
                    k = varargin[2]
                    deleteat!(varargin, 2)
                end
            end
            deleteat!(varargin, 1)
        end

        # Check named inputs, if they exist.
        j = 1
        while j < length(varargin)
            if _mstrcmpi(varargin[j], "numpts")
                numpts = varargin[j+1]
                deleteat!(varargin, j:j+1)
            elseif _mstrcmpi(varargin[j], "legends")
                legends = varargin[j+1]
                deleteat!(varargin, j:j+1)
            else
                j = j + 1
            end
        end
    end
    args = varargin   # Additional plotting args.
    return k, ee, numpts, legends, args
end

"""
    ax = chebellipseplot(u, args...)

Port of @chebfun/chebellipseplot.m (deprecated): same as
[`plotregion`](@ref).
"""
function chebellipseplot(ax::ChebAxes, u::AbstractChebfun, varargin...)
    cheb_warn("CHEBFUN:CHEBFUN:chebellipseplot:deprecated",
              "CHEBELLIPSEPLOT is deprecated.  Please use PLOTREGION instead.")
    return plotregion(ax, u, varargin...)
end
