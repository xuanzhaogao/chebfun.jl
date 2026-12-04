# Plotting methods of the CHEBMATRIX, ADCHEBFUN, CHEBFUN2 (SEPARABLEAPPROX),
# CHEBFUN2V, CHEBFUN3 and CHEBFUN3V classes: ports of the graphics parts of
# their MATLAB plot methods, built on the data functions of those components
# (surfData, contourData, waterfallData, quiverData, sliceData, ...).  Each
# records graphics on a ChebAxes before rendering.

# ------------------------------------------------------------- CHEBMATRIX --

_cm_minsize(b) = minimum(_cm_size(b))
_cm_isQuasi(A) = all(b -> isfinite(_cm_minsize(b)), A.blocks)

"""
    ax = Chebfun.plot([ax,] A::ChebMatrix, args...)

Port of @chebmatrix/plot.m: a CHEBMATRIX whose blocks are all functions or
scalars is plotted as a quasimatrix (column-major block order, as MATLAB's
`reshape(A.blocks, 1, [])`); one with operator blocks is shown with SPY.
"""
function plot(ax::ChebAxes, A::AbstractChebMatrix, varargin...)
    if isempty(A)
        ax.output = (_mplot!(ax, zeros(0, 0)),)
        return ax
    end
    if !_cm_isQuasi(A)
        return spy(ax, A, varargin...)
    end
    Q = quasimatrix(Any[b for b in vec(A.blocks)])
    args = Any[v isa AbstractChebMatrix ? quasimatrix(Any[b for b in vec(v.blocks)]) : v
               for v in varargin]
    return plot(ax, Q, args...)
end

"""
    ax = plotcoeffs([ax,] A::ChebMatrix, args...)

Port of @chebmatrix/plotcoeffs.m: PLOTCOEFFS of the blocks (as a
quasimatrix); an error for operator blocks.
"""
function plotcoeffs(ax::ChebAxes, A::AbstractChebMatrix, varargin...)
    if isempty(A)
        ax.output = (_mplot!(ax, zeros(0, 0)),)
        return ax
    end
    if !_cm_isQuasi(A)
        cheb_error("CHEBFUN:CHEBMATRIX:plotcoeffs:notQuasi",
                   "PLOTCOEFFS does not support CHEBMATRIX objects of size INFxINF.")
    end
    return plotcoeffs(ax, quasimatrix(Any[b for b in vec(A.blocks)]), varargin...)
end

"""
    ax = waterfall([ax,] A::ChebMatrix, args...)

Port of @chebmatrix/waterfall.m: a WATERFALL of each row of blocks
(`"edgecolors", c` colours the rows).
"""
function waterfall(ax::ChebAxes, u::AbstractChebMatrix, varargin...)
    varargin = collect(Any, varargin)
    if !all(b -> isfinite(_cm_minsize(b)), u.blocks)
        cheb_error("CHEBFUN:CHEBMATRIX:waterfall:dim",
                   "WATERFALL only supports CHEBMATRICES whose blocks have at least one finite dimension.")
    end
    col = nothing
    k = 1
    while k <= length(varargin)
        if _mstrcmpi(varargin[k], "edgecolors")
            col = varargin[k+1]
            deleteat!(varargin, k:k+1)
        else
            k = k + 1
        end
    end
    blocks = u.blocks
    numRows = size(blocks, 1)
    if numRows > 1 && size(blocks, 2) == 1
        blocks = permutedims(blocks)
        numRows = size(blocks, 1)
    end
    h = Any[]
    holdState = ishold(ax)
    if all(size(blocks) .> 1)
        col = _MATLAB_COLORORDER
    end
    for k in 1:numRows
        colorData = Any[]
        if col !== nothing
            if col isa AbstractVector && !(eltype(col) <: Real)
                colorData = Any["edgecolor", col[k]]
            elseif col isa AbstractMatrix && size(col, 1) > 1
                colorData = Any["edgecolor", col[k, :]]
            else
                colorData = Any["edgecolor", col]
            end
        end
        uk = quasimatrix(Any[b for b in blocks[k, :]])
        waterfall(ax, uk, varargin..., colorData...)
        push!(h, ax.output[1])
        hold(ax, true)
    end
    if !holdState
        hold(ax, false)
    end
    ax.output = (h,)
    return ax
end

# Port of the LOGLOG, SEMILOGX, SEMILOGY methods in @chebmatrix/chebmatrix.m.
for (fn, name, xs, ys) in ((:loglog, "LOGLOG", true, true), (:semilogx, "SEMILOGX", true, false),
                           (:semilogy, "SEMILOGY", false, true))
    @eval function $fn(ax::ChebAxes, A::AbstractChebMatrix, varargin...)
        if !_cm_isQuasi(A)
            cheb_error("CHEBFUN:CHEBMATRIX:" * $(string(fn)) * ":infBlock",
                       $name * " plot of infinite blocks is not supported.")
        end
        # Standard CHEBMATRIX/PLOT():
        plot(ax, A, varargin...)
        h = ax.output[1:3]
        # Strip negative data:
        for j in 1:3, hk in h[j]
            if $(fn === :loglog)
                # (As in MATLAB, the clipped x-data are assigned to yData.)
                xData = copy(hk.XData); xData[xData .< 0] .= 0
                hk.YData = xData
                yData = copy(hk.YData); yData[yData .< 0] .= 0
                hk.YData = yData
            elseif $(fn === :semilogx)
                xData = copy(hk.XData); xData[xData .< 0] .= 0
                hk.XData = xData
            else
                yData = copy(hk.YData); yData[yData .< 0] .= 0
                hk.YData = yData
            end
        end
        $xs && _axset!(ax, "XScale", "log")
        $ys && _axset!(ax, "YScale", "log")
        ax.output = h
        return ax
    end
end

"""
    ax = Chebfun.spy([ax,] A::ChebMatrix, args...)

Port of @chebmatrix/spy.m: the sparsity pattern of the discretization of the
CHEBMATRIX `A` (default dimension 10 per piece, CHEBCOLLOC2), with grey
lines between the blocks.  Options `"dimension", n`, `"domain", d`,
`"discretization", disc` and a CHEBOPPREF.
"""
function spy(ax::ChebAxes, A::AbstractChebMatrix, varargin...)
    varargin = collect(Any, varargin)
    dom = A.domain
    prefIdx = findfirst(v -> v isa ChebopPref, varargin)
    if prefIdx !== nothing
        pref = varargin[prefIdx]
        deleteat!(varargin, prefIdx)
        dim = pref.dimension[1]
    else
        pref = cheboppref()
        pref.discretization = chebcolloc2
        dim = length(dom) == 2 ? 10 : 6
    end
    k = 1
    while k < length(varargin)
        if _mstrncmpi(varargin[k], "dimension", 3)
            dim = varargin[k+1]
            deleteat!(varargin, k:k+1)
        elseif _mstrncmpi(varargin[k], "domain", 3)
            dom = chebmatrix_mergeDomains(dom, varargin[k+1])
            deleteat!(varargin, k:k+1)
        elseif _mstrncmpi(varargin[k], "discretization", 4)
            discType = varargin[k+1]
            if _isstr(discType)
                discType = getproperty(@__MODULE__, Symbol(_mstr(discType)))
            end
            pref.discretization = discType
            deleteat!(varargin, k:k+1)
        else
            k = k + 1
        end
    end
    dim = vec([dim;])
    if length(dim) == 1
        dim = fill(dim[1], length(dom) - 1)
    end
    holdState = ishold(ax)
    data = matrix(A, dim, dom, pref)
    _mspy!(ax, data, varargin...)
    hold(ax, true)
    _mxlabel!(ax, "piecewise dimension = [" * join(string.(Int.(dim)), ",") * "]")
    m, n = blockSizes(A; nargout = 2)
    m = Float64.(m); n = Float64.(n)
    m[isinf.(m)] .= sum(dim)
    n[isinf.(n)] .= sum(dim)
    if size(A.blocks, 1) > 1
        csrow = cumsum(m[:, 1])
        rowdiv = csrow[1:end-1] .+ 1 / 2
        colmax = sum(n[1, :])
        _mplot!(ax, [0; colmax + 1], permutedims([rowdiv rowdiv]), "color", [0.6, 0.6, 0.6])
    end
    if size(A.blocks, 2) > 1
        cscol = cumsum(n[1, :])
        coldiv = cscol[1:end-1] .+ 1 / 2
        rowmax = sum(m[:, 1])
        _mplot!(ax, permutedims([coldiv coldiv]), [0; rowmax + 1], "color", [0.6, 0.6, 0.6])
    end
    if !holdState
        hold(ax, false)
    end
    ax.output = ()
    return ax
end

# (@linop/spy.m is not ported: see src/linop/linop.jl.)
spy(ax::ChebAxes, L::LinOp, varargin...) = spy(L, varargin...)

# -------------------------------------------------------------- ADCHEBFUN --

# Ports of the PLOT, LOGLOG, SEMILOGX, SEMILOGY methods of @adchebfun: plot
# the CHEBFUN part.
plot(ax::ChebAxes, f::ADChebfun, varargin...) = plot(ax, f.func, varargin...)
loglog(ax::ChebAxes, f::ADChebfun, varargin...) = loglog(ax, f.func, varargin...)
semilogx(ax::ChebAxes, f::ADChebfun, varargin...) = semilogx(ax, f.func, varargin...)
semilogy(ax::ChebAxes, f::ADChebfun, varargin...) = semilogy(ax, f.func, varargin...)

# ---------------------------------------------------------- SEPARABLEAPPROX --

for fn in (:contour, :contour3, :pivotplot, :plotcoeffs2, :quiver, :quiver3,
           :slice, :isosurface, :scan, :coreplot)
    @eval begin
        $fn(f, varargin...) = _makie_render($fn(ChebAxes(), f, varargin...))
        $fn(ax::ChebAxes, f, varargin...) = throw(MethodError($fn, (ax, f, varargin...)))
    end
end

contourf(f, varargin...; kwargs...) = _makie_render(contourf(ChebAxes(), f, varargin...; kwargs...))
contourf(ax::ChebAxes, f, varargin...) = throw(MethodError(contourf, (ax, f, varargin...)))

# Draw the data of a SEPARABLEAPPROX surface plot (surfData MStruct).
function _sa_drawsurf!(ax::ChebAxes, data::MStruct)
    h = _msurface!(ax, "surf", data.x, data.y, data.z, data.C, data.options...)
    if isfield(data, :xlim)
        _axset!(ax, "XLim", data.xlim, "YLim", data.ylim)
    end
    return h
end

"""
    ax = surf([ax,] f::ChebFun2, args...)   /   surf(x, y, f)   /   surf(f, C)

Port of @separableApprox/surf.m: the surface of `f` on a 200 x 200 grid
(`"numpts", n`), with `'facecolor','interp','edgealpha',.5,'edgecolor','none'`.
"""
function surf(ax::ChebAxes, f::SeparableApprox, varargin...)
    if isempty(f)
        ax.output = (_msurface!(ax, "surf", zeros(0, 0)),)
        return ax
    end
    data = surfData(f, varargin...)
    h = _sa_drawsurf!(ax, data)
    if length(varargin) >= 2 && varargin[1] isa SeparableApprox
        _mxlabel!(ax, "x")
        _mylabel!(ax, "y")
    end
    ax.output = (h,)
    return ax
end

"""
    ax = Chebfun.surface([ax,] f::ChebFun2, args...)

Port of @separableApprox/surface.m: two low-level surfaces (the grid and its
transpose) on a 200 x 200 grid.
"""
function surface(ax::ChebAxes, f::SeparableApprox, varargin...)
    if isempty(f)
        ax.output = (_msurface!(ax, "surf", zeros(0, 0); lowlevel = true),)
        return ax
    end
    holdState = ishold(ax)
    data = surfaceData(f, varargin...)
    h1 = _msurface!(ax, "surf", data.x, data.y, data.z, data.options...; lowlevel = true)
    hold(ax, true)
    h2 = _msurface!(ax, "surf", data.xT, data.yT, data.zT, data.options...; lowlevel = true)
    holdState || hold(ax, false)
    ax.output = (h1, h2)
    return ax
end

"""
    ax = Chebfun.plot([ax,] f::ChebFun2, args...)

Port of @separableApprox/plot.m: the surface of a real `f`, a phase portrait
of a complex `f`, `"zebra"` (black and white), or with a short LineSpec the
pivot locations (and the row and column lines through them) on the domain.
"""
function plot(ax::ChebAxes, f::SeparableApprox, varargin...)
    holdState = ishold(ax)
    data = plotData(f, varargin...)
    if isfield(data, :rectangle)
        # Pivot plot.
        _mrectangle!(ax, "Position", data.rectangle, "LineWidth", 2)
        hold(ax, true)
        _axset!(ax, "XLim", data.axis[1:2], "YLim", data.axis[3:4], "DataAspectRatio", [1, 1, 1])
        # (MATLAB's axis equal frees the x-limits and adjusts the y-limits to
        # the figure's aspect ratio, which is not modelled.)
        ax.props.XLimMode = "auto"
        crosses = data.pivots
        extraopts = Any["Marker", data.marker, "LineStyle", "none", "Color", data.color]
        h = _mplot!(ax, crosses[:, 1], crosses[:, 2], extraopts..., "MarkerSize", 7,
                    data.options...)
        if data.lineStyle != "none" && isfield(data, :colLinesX)
            opts = Any["LineStyle", data.lineStyle, "color", data.color]
            _mline!(ax, data.colLinesX, data.colLinesY, opts...)
            _mline!(ax, data.rowLinesX, data.rowLinesY, opts...)
        end
        hold(ax, false)
    elseif isfield(data, :caxis)
        # Phase portrait.
        h = _msurface!(ax, "surf", data.x, data.y, data.z, data.C)
        _mset!(h, "EdgeColor", "none")
        _axset!(ax, "CLim", data.caxis)
        ax.props.Colormap = _matlab_hsv(600)
        ax.props.View = [0.0, 90.0]
        _axset!(ax, "DataAspectRatio", [1, 1, 1])
        ax.props.Visible = "off"
    else
        h = _sa_drawsurf!(ax, data)
        if isfield(data, :zebra)
            ax.props.View = [0.0, 90.0]
            cl = maximum(abs, filter(isfinite, vec(h.CData)))
            _axset!(ax, "CLim", [-cl, cl])
            ax.props.Colormap = [0 0 0; 1 1 1]
        end
    end
    if !holdState
        hold(ax, false)
    end
    ax.output = (h,)
    return ax
end

# Shared body of contour, contourf, contour3.
function _sa_contour(ax::ChebAxes, kind, f, varargin)
    data = _sa_contourData(kind, f, varargin...)
    if isfield(data, :pivots) && data.pivots !== nothing
        plot(ax, f, varargin[findfirst(v -> _mstrcmpi(v, "pivots"), collect(varargin))+1])
        hold(ax, true)
    end
    h = _mcontour!(ax, kind, data.x, data.y, data.z, data.args...)
    ax.output = (h,)
    return ax
end

"""
    ax = contour([ax,] f::ChebFun2, args...)   (also contourf, contour3)
    ax = contour([ax,] X, Y, f::ChebFun2, args...)

Ports of @separableApprox/contour.m, contourf.m, contour3.m: contour lines
of `f` on a 200 x 200 grid (`"numpts", n`; levels `n` or a vector;
`"pivots", style` also plots the pivots). Pass numeric grid matrices `X`
and `Y` to sample `f` on that grid. The `"contour"` object holds the grid
data and `LevelList`.
"""
contour(ax::ChebAxes, f::SeparableApprox, varargin...) = _sa_contour(ax, "contour", f, varargin)
contourf(ax::ChebAxes, f::SeparableApprox, varargin...) = _sa_contour(ax, "contourf", f, varargin)
contour3(ax::ChebAxes, f::SeparableApprox, varargin...) = _sa_contour(ax, "contour3", f, varargin)

contour(ax::ChebAxes, x::_SANum, y::_SANum, f::ChebFun2, varargin...) =
    _sa_contour(ax, "contour", x, (y, f, varargin...))
contourf(ax::ChebAxes, x::_SANum, y::_SANum, f::ChebFun2, varargin...) =
    _sa_contour(ax, "contourf", x, (y, f, varargin...))
contour3(ax::ChebAxes, x::_SANum, y::_SANum, f::ChebFun2, varargin...) =
    _sa_contour(ax, "contour3", x, (y, f, varargin...))

"""
    ax = waterfall([ax,] f::ChebFun2, args...)

Port of @separableApprox/waterfall.m: MATLAB's WATERFALL of `f` on a
200 x 200 grid, or with a LineSpec the pivots and the column and row slices
through them (`"nslices", n`).
"""
function waterfall(ax::ChebAxes, f::SeparableApprox, varargin...)
    data = waterfallData(f, varargin...)
    if isfield(data, :z)
        h = _msurface!(ax, "mesh", data.x, data.y, data.z)
        h.MeshStyle = "row"
        h._Waterfall = true
        ax.output = (h,)
        return ax
    end
    holdState = ishold(ax)
    # The LineSpec (MATLAB: the first argument other than the options):
    argin = Any[]
    k = 1
    while k <= length(varargin)
        if any(o -> _mstrcmpi(varargin[k], o), ("nslices", "color", "marker", "markersize"))
            k += 2
        else
            push!(argin, varargin[k])
            k += 1
        end
    end
    s = _mstr(argin[1])
    ll = [m.match for m in eachmatch(r"[-:.]+", s)]
    if !isempty(ll)
        if ll[1] == "."
            ll = String[]
        elseif ll[1] == ".-"
            ll[1] = "-"
        end
    end
    P = data.pivots
    defaultopts = Any["markersize", 20, "marker", "."]
    if isempty(ll)
        h = _mplot!(ax, P[:, 1], P[:, 2], data.pivotValues, ".", defaultopts..., data.options...;
                    dim3 = true)
    else
        lineopts = Any["linewidth", 2, "linestyle", ll[1]]
        dom = f.domain
        h = MStruct[]
        for jj in 1:data.nslices
            # (As MATLAB: CHEBFUN/PLOT3 of the slices, built from their values.)
            xxTemp = chebfun(P[jj, 1], dom[1:2])
            yyTemp = chebfun([-1.0, 1.0], dom[3:4])
            zzTemp = chebfun(data.colSlices[:, jj], dom[1:2])
            _setCOI!(ax, jj)
            _mplot!(ax, [P[jj, 1]], [P[jj, 2]], [data.pivotValues[jj]], ".", defaultopts...,
                    data.options...; dim3 = true)
            hold(ax, true)
            _setCOI!(ax, jj)
            plot3(ax, xxTemp, yyTemp, zzTemp, lineopts...)
            append!(h, ax.output[1])
            hold(ax, true)
        end
        for jj in 1:data.nslices
            xxTemp = chebfun([-1.0, 1.0], dom[1:2])
            yyTemp = chebfun(P[jj, 2], dom[3:4])
            zzTemp = chebfun(vec(data.rowSlices[jj, :]), dom[3:4])
            _setCOI!(ax, jj)
            plot3(ax, xxTemp, yyTemp, zzTemp, lineopts...)
            append!(h, ax.output[1])
            hold(ax, true)
        end
        _axset!(ax, "DataAspectRatio", [1, 1, 1])
        holdState || hold(ax, false)
    end
    ax.output = (h,)
    return ax
end

"""
    ax = pivotplot([ax,] f::ChebFun2, args...)

Port of @separableApprox/pivotplot.m: the absolute values of the pivots on a
semilogy (or `"loglog"`) scale.
"""
function pivotplot(ax::ChebAxes, f::SeparableApprox, varargin...)
    isempty(f) && cheb_error("CHEBFUN:SEPARABLEAPPROX:pivotplot:empty",
                             "Empty SEPARABLEAPPROX has no pivots to plot")
    args = collect(Any, varargin)
    data = pivotplotData(f, args...)
    j = findfirst(v -> _mstrcmpi(v, "loglog"), args)
    j === nothing || deleteat!(args, j)
    holdState = ishold(ax)
    h = _msemilogy!(ax, data.y, args...)
    if data.loglog && !holdState
        _axset!(ax, "XScale", "log")
    end
    holdState || hold(ax, false)
    ax.output = (h,)
    return ax
end

"""
    axs = plotcoeffs(f::ChebFun2, args...)

Port of @separableApprox/plotcoeffs.m: two axes (MATLAB subplots), the
coefficients of the column slices and of the row slices.
"""
function plotcoeffs(ax::ChebAxes, f::SeparableApprox, varargin...)
    ax1 = plotcoeffs(ax, f.cols, varargin...)
    _mtitle!(ax1, "Column slices")
    ax2 = plotcoeffs(ChebAxes(), f.rows, varargin...)
    _mtitle!(ax2, "Row slices")
    return [ax1, ax2]
end

"""
    ax = plotcoeffs2([ax,] f::ChebFun2)

Port of @separableApprox/plotcoeffs2.m: STEM3 of the absolute values of the
bivariate coefficients on a logarithmic z-scale.
"""
function plotcoeffs2(ax::ChebAxes, f::SeparableApprox)
    data = plotcoeffs2Data(f)
    h = _mstem3!(ax, data.x, data.y, data.z, "fill", "markerfacecolor", "k",
                 "markeredgecolor", "k")
    _axset!(ax, "ZScale", "log")
    ax.props.View = [40.0, 20.0]
    _mtitle!(ax, "Bivariate coefficients")
    _mxlabel!(ax, "Degree of polynomial (rows)")
    _mylabel!(ax, "Degree of polynomial (columns)")
    _mzlabel!(ax, "Magnitude of coefficient")
    ax.output = (h,)
    return ax
end

# Draw quiver / quiver3 data.
function _quiverdata!(ax::ChebAxes, data::MStruct)
    isempty(data) && return (ax.output = (MStruct[],); ax)
    if isfield(data, :w)
        h = _mquiver!(ax, data.x, data.y, data.z, data.u, data.v, data.w, data.options...;
                      dim3 = true)
    else
        h = _mquiver!(ax, data.x, data.y, data.u, data.v, data.options...)
        if isfield(data, :axis) && !ishold(ax)
            _axset!(ax, "XLim", data.axis[1:2], "YLim", data.axis[3:4])
        end
    end
    ax.output = (h,)
    return ax
end

"""
    ax = quiver([ax,] F::ChebFun2v, args...)   /   quiver(f, g, ...)   /   quiver3(F)

Ports of @chebfun2v/quiver.m, quiver3.m and @separableApprox/quiver.m,
quiver3.m: arrows of the vector field on a grid (`"numpts", n`; default 10
x 10, 20 x 20 for quiver3).  The `"quiver"` object holds `XData`, `UData`,
...; MATLAB's automatic arrow scaling is applied when drawing.
"""
quiver(ax::ChebAxes, F::ChebFun2v, varargin...) = _quiverdata!(ax, quiverData(F, varargin...))
quiver(ax::ChebAxes, f::SeparableApprox, varargin...) = _quiverdata!(ax, quiverData(f, varargin...))
quiver3(ax::ChebAxes, F::ChebFun2v, varargin...) = _quiverdata!(ax, quiver3Data(F, varargin...))
quiver3(ax::ChebAxes, f::SeparableApprox, varargin...) =
    _quiverdata!(ax, quiver3Data(f, varargin...))

"""
    ax = surf([ax,] F::ChebFun2v, args...)

Port of @chebfun2v/surf.m: the parametric surface of a CHEBFUN2V with three
components (with a LineStyle, the images of the sides of the domain).
"""
function surf(ax::ChebAxes, F::ChebFun2v, varargin...)
    data = surfData(F, varargin...)
    holdState = ishold(ax)
    h = _sa_drawsurf!(ax, data)
    if isfield(data, :lines)
        hold(ax, true)
        for L in data.lines
            _mplot!(ax, L[:, 1], L[:, 2], L[:, 3], "linewidth", 2, "color", data.color,
                    "linestyle", data.linestyle; dim3 = true)
        end
        holdState || hold(ax, false)
    end
    ax.output = (h,)
    return ax
end

# ----------------------------------------------------------------- CHEBFUN3 --

"""
    ax = Chebfun.plot([ax,] f::ChebFun3)

Port of @chebfun3/plot.m: SLICE plots of `f` on the six faces of its domain
(151^3 grid; `angle(-f)` with an hsv colormap for complex `f`), shading
interp.  (A parametrised volume `plot(x, y, z[, f])` gives the six faces as
CHEBFUN2 surfaces.)
"""
function plot(ax::ChebAxes, f::ChebFun3, varargin...)
    holdState = ishold(ax)
    d = plotData(f, varargin...)
    if isfield(d, :faces)
        hs = MStruct[]
        for (x, y, z, F) in d.faces
            surf(ax, x, y, z, F)
            push!(hs, ax.output[1])
            hold(ax, true)
        end
        holdState || hold(ax, false)
        ax.output = (hs,)
        return ax
    end
    h = _mslice!(ax, d.xx, d.yy, d.zz, d.v, d.xSlices, d.ySlices, d.zSlices)
    _mshading!(ax, "interp")
    if d.isReal
        ax.props.XLimMode = ax.props.YLimMode = ax.props.ZLimMode = "auto"  # axis tight
    else
        _axset!(ax, "CLim", [-pi, pi])
        ax.props.Colormap = "hsv"
        _axset!(ax, "DataAspectRatio", [1, 1, 1])
    end
    holdState || hold(ax, false)
    ax.output = (h,)
    return ax
end

"""
    ax = slice([ax,] f::ChebFun3)   /   slice(f, xs, ys, zs)

Port of @chebfun3/slice.m (without the GUI): slices of `f` through the
point where it is maximal (or at `xs`, `ys`, `zs`), 51^3 grid.
"""
function slice(ax::ChebAxes, f::ChebFun3, varargin...)
    holdState = ishold(ax)
    d = sliceData(f, varargin...)
    h = _mslice!(ax, d.xx, d.yy, d.zz, d.v, d.xslice, d.yslice, d.zslice)
    _mshading!(ax, "interp")
    if !d.isReal
        _axset!(ax, "CLim", [-pi, pi])
        ax.props.Colormap = "hsv"
    end
    holdState || hold(ax, false)
    ax.output = (h,)
    return ax
end

"""
    ax = isosurface([ax,] f::ChebFun3, args...)

Port of @chebfun3/isosurface.m (without the GUI): the level surface(s) of
`f` (three levels with `"noslider"`).  The graphics objects hold the sampled volume and isovalues.
"""
function isosurface(ax::ChebAxes, f::ChebFun3, varargin...)
    holdState = ishold(ax)
    d = isosurfaceData(f, varargin...)
    hs = MStruct[]
    for v in d.isovals
        push!(hs, _misosurface!(ax, d.xx, d.yy, d.zz, d.v, v))
        hold(ax, true)
    end
    ax.props.View = [-37.5, 30.0]
    length(d.isovals) == 3 && _mtitle!(ax, "Three level surfaces")
    holdState || hold(ax, false)
    ax.output = (hs,)
    return ax
end

"""
    frames = scan(f::ChebFun3[, dim][, "hold"])

Port of @chebfun3/scan.m: the slices of `f` in direction `dim` shown one
after the other (9 frames, or 3 slices held in one axes with `"hold"`).
"""
function scan(ax::ChebAxes, f::ChebFun3, varargin...)
    d = scanData(f, varargin...)
    holdState = ishold(ax)
    frames = ChebAxes[]
    try
        for s in d.slices
            if !d.isHold && !isempty(frames)
                ax = ChebAxes()
            end
            xs = d.dim == 1 ? [s] : Float64[]
            ys = d.dim == 2 ? [s] : Float64[]
            zs = d.dim == 3 ? [s] : Float64[]
            _mslice!(ax, d.xx, d.yy, d.zz, d.v, xs, ys, zs)
            _mshading!(ax, "interp")
            if !d.isReal
                _axset!(ax, "CLim", [-pi, pi])
                ax.props.Colormap = "hsv"
            end
            d.isHold ? hold(ax, true) : push!(frames, ax)
        end
    finally
        d.isHold && hold(ax, holdState)
    end
    d.isHold && push!(frames, ax)
    return frames
end
scan(f::ChebFun3, varargin...) = _makie_render.(scan(ChebAxes(), f, varargin...))

"""
    axs = surf(f::ChebFun3)

Port of @chebfun3/surf.m (the initial state of its GUI): three axes with the
surfaces of `f` on the slices x = a, y = c and z = e of its domain.
"""
function surf(ax::ChebAxes, f::ChebFun3, varargin...)
    d = surfData(f, varargin...)
    axs = ChebAxes[]
    for (k, (X, Y, V)) in enumerate((d.yz, d.xz, d.xy))
        a = k == 1 ? ax : ChebAxes()
        _msurface!(a, "surf", X, Y, V)
        _axset!(a, "ZLim", d.Bnd)
        push!(axs, a)
    end
    return axs
end

"""
    ax = coreplot([ax,] f::ChebFun3)

Port of @chebfun3/coreplot.m: SCATTER3 of the entries of the core tensor,
coloured by `log10` of their magnitude.
"""
function coreplot(ax::ChebAxes, f::ChebFun3, varargin...)
    d = coreplotData(f)
    d === nothing && return ax
    h = _mscatter3!(ax, d.ind1, d.ind2, d.ind3, d.c)
    _mtitle!(ax, "logarithm of the magnitude of entries in the core tensor")
    ax.output = (h,)
    return ax
end

"""
    axs = plotcoeffs(f::ChebFun3, args...)

Port of @chebfun3/plotcoeffs.m: three axes (MATLAB subplots) with the
coefficients of the columns, rows and tubes.
"""
function plotcoeffs(ax::ChebAxes, f::ChebFun3, varargin...)
    _, fCols, fRows, fTubes = tucker(f; nargout = 4)
    axs = ChebAxes[]
    for (F, t) in ((fCols, "Cols"), (fRows, "Rows"), (fTubes, "Tubes"))
        a = plotcoeffs(isempty(axs) ? ax : ChebAxes(), F, varargin...)
        _mtitle!(a, t)
        push!(axs, a)
    end
    axs[1].props.XLabel = ""
    axs[3].props.XLabel = " "
    return axs
end

"""
    quiver3([ax,] F::ChebFun3v[, scale][, LineSpec], args...)

Plot the vector field on a uniform 7 × 7 × 7 grid with limits set to its
domain, as in MATLAB's `@chebfun3v/quiver3.m`. A positive `scale` stretches
the automatically scaled arrows. Use `0` or `"off"` to plot unscaled
vectors. A marker in `LineSpec` replaces each arrowhead with a marker at
the arrow base. Use `.` to omit both the marker and the arrowhead.
"""
function quiver3(ax::ChebAxes, F::ChebFun3v, varargin...)
    samples = quiver3Data(F, varargin...)
    if samples === nothing
        empty = ntuple(_ -> Float64[], 6)
        ax.output = (_mquiver!(ax, empty...; dim3 = true),)
        return ax
    end
    scale = nothing
    if !isempty(varargin)
        arg = first(varargin)
        if arg isa Real || _mstrcmpi(arg, "off")
            scale = arg isa Real ? arg : 0
            varargin = Base.tail(varargin)
        end
    end
    h = _mquiver!(ax, samples..., varargin...; dim3 = true, scale)
    dom = F.components[1].domain
    _axset!(ax, "XLim", dom[1:2], "YLim", dom[3:4], "ZLim", dom[5:6])
    ax.output = (h,)
    return ax
end

"""
    mesh(f)

MESH is not supported for SEPARABLEAPPROX objects (port of
@separableApprox/mesh.m).
"""
mesh(f::SeparableApprox, args...) =
    cheb_error("CHEBFUN:SEPARABLEAPPROX:mesh:noSupport",
               "MESH for SEPARABLEAPPROX objects is not supported.")
