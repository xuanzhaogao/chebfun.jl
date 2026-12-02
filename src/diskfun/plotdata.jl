# Plot data of DISKFUN and DISKFUNV objects: the data parts of @diskfun/plot.m,
# surf.m, surface.m, contour.m, contourf.m, contour3.m, plotcoeffs.m,
# plotcoeffs2.m, pivotplot.m, waterfall.m, quiver.m, quiver3.m and
# @diskfunv/quiver.m. These functions return MStructs with the arrays MATLAB would
# pass to its plotting commands (Cartesian coordinates of the disk).

# The unit circle drawn around the disk (MATLAB plots it with '--' or 'k-').
function _diskfun_circle(N)
    th = vcat(trigpts(N, [-pi, pi]), pi)
    r = exp.(1im .* th)
    return real(r), imag(r)
end

"""
    data = plotData(f::DiskFun)               (surface plot, see surfData)
    data = plotData(f::DiskFun, "zebra")
    data = plotData(f::DiskFun, S)            (S a line spec: pivot plot)

Data of PLOT(F) for a DISKFUN (port of the data part of @diskfun/plot.m).
With a line specification string S (fewer than 5 characters): the unit
circle, the pivot locations in Cartesian coordinates (and their reflections
through the origin), the marker/line style and, if a line style is given,
the column slices (lines through the origin) and the row circles through the
pivots.  Otherwise the surface data.  `axis` is [-1, 1, -1, 1] ("axis
square", view(2)).
"""
function plotData(f::DiskFun, varargin...; holdState::Bool = false)
    if !isempty(varargin)
        s = varargin[1] isa Symbol ? String(varargin[1]) : varargin[1]
        if s isa AbstractString && length(s) < 5
            dom = f.domain
            # (MATLAB draws the dashed unit circle when hold is off.)
            cx, cy = _diskfun_circle(200)
            th = vcat(trigpts(holdState ? 100 : 200, dom[1:2]), dom[2])

            ll = [m.match for m in eachmatch(r"[-:.]+", s)]
            cc = [m.match for m in eachmatch(r"[bgrcmykw]", s)]       # color
            mm = [m.match for m in eachmatch(r"[.ox+*sdv^<>ph]", s)]  # marker

            if !isempty(ll)
                if lowercase(ll[1]) == "."
                    ll = String[]
                elseif lowercase(ll[1]) == ".-"
                    ll[1] = "-"
                end
            end
            plotline = !isempty(ll)  # Plot row and col pivot lines?
            isempty(mm) && (mm = ["."])
            isempty(cc) && (cc = ["b"])

            pivots = f.pivotLocations
            pivotsCart = zeros(size(pivots, 1), 2)
            pivotsCart[:, 1] = pivots[:, 2] .* cos.(pivots[:, 1]) # x=rcosth
            pivotsCart[:, 2] = pivots[:, 2] .* sin.(pivots[:, 1]) # y=rsinth
            pivotsCart = vcat(pivotsCart, -pivotsCart[:, 1:2])

            data = MStruct(circleX = cx, circleY = cy, pivots = pivotsCart,
                           marker = mm[1], color = cc[1], markerSize = 7,
                           lineStyle = plotline ? ll[1] : "none",
                           options = Any[varargin[2:end]...], axis = [-1.0, 1.0, -1.0, 1.0])
            if plotline
                colSlices = zeros(0, 2)
                rowCircs = ComplexF64[]
                for k in 1:size(pivots, 1)
                    if abs(pivotsCart[k, 1]) > 100 * eps()  # special case if x=0
                        temp = [cos(pivots[k, 1]) sin(pivots[k, 1])]
                        colSlices = vcat(colSlices, temp, -temp, [NaN NaN])
                    else # case where x=0 so slope is undef
                        colSlices = vcat(colSlices, [0.0 -1.0; 0.0 1.0], [NaN NaN])
                    end
                    if pivotsCart[k, 2] == 0
                        rowCircs = vcat(rowCircs, 0.0, NaN)
                    else
                        rowCircs = vcat(rowCircs, pivots[k, 2] .* exp.(1im .* th), NaN)
                    end
                end
                data.colSlices = colSlices
                data.rowCircs = rowCircs
            end
            return data
        else
            if s isa AbstractString && s == "zebra"
                data = surfData(f)
                data.zebra = true
                # (caxis symmetric about 0, black/white colormap, unit circle.)
                data.circleX, data.circleY = real.(exp.(1im .* pi .* linspace(-1, 1, 101))),
                                             imag.(exp.(1im .* pi .* linspace(-1, 1, 101)))
                return data
            else
                return surfData(f, varargin...)
            end
        end
    else
        return invoke(plotData, Tuple{SeparableApprox}, f)
    end
end

"""
    data = surfData(f::DiskFun, ...)
    data = surfData(f::DiskFun, "numpts", n)

Data of SURF(F) for a DISKFUN (port of the data part of @diskfun/surf.m):
the surface on the polar grid of `numpts` x `numpts` (default 200)
equispaced points in theta and r, in Cartesian coordinates
(x = r cos(theta), y = r sin(theta)).
"""
function surfData(f::DiskFun, varargin...)
    if isempty(f)
        return MStruct(x = Float64[], y = Float64[], z = Float64[], C = Float64[], options = Any[])
    end

    minPlotNum = 200
    defaultOpts = Any["facecolor", "interp", "edgealpha", 0.5, "edgecolor", "none"]

    args = Any[varargin...]
    argin = Any[]
    while !isempty(args)
        if _sa_streq(args[1], "numpts")
            minPlotNum = args[2]
            deleteat!(args, 1:2)
        else
            push!(argin, popfirst!(args))
        end
    end
    nargin = 1 + length(varargin)

    if nargin == 1 || (nargin > 1 && !isempty(argin) && !(argin[1] isa SeparableApprox)) ||
       (nargin == 3 && isempty(argin))
        dom = f.domain
        t = linspace(dom[1], dom[2], minPlotNum)
        r = linspace(dom[3], dom[4], minPlotNum)
        C = fevalm(f, t, r)
        tt, rr = _sa_meshgrid(t, r)

        xx = rr .* cos.(tt)
        yy = rr .* sin.(tt)
        if mnorm(C .- C[1, 1], Inf) < 1e-10
            C = fill(C[1, 1], size(C))
        end
        return MStruct(x = xx, y = yy, z = C, C = C, options = vcat(defaultOpts, argin),
                       xlim = [-1.0, 1.0], ylim = [-1.0, 1.0])
    else
        # (MATLAB: surf@separableApprox(f, varargin{:}).)
        return invoke(surfData, Tuple{SeparableApprox,Vararg{Any}}, f, varargin...)
    end
end

"""
    data = contourData(f::DiskFun, ...)
    data = contourData(f::DiskFun, n)  /  contourData(f, v)
    data = contourData(theta, r, f::DiskFun, ...)      (polar grid matrices)
    data = contourData(x, y, f::DiskFun, ...)          (x, y DISKFUN objects)
    data = contourData(f::DiskFun, "numpts", n)
    data = contourData(f::DiskFun, "pivots", style)

Data of CONTOUR, CONTOURF and CONTOUR3 for a DISKFUN (port of the data parts
of @diskfun/contour.m, contourf.m, contour3.m): the values `z` of f on a
`numpts` x `numpts` (default 200) polar grid and the Cartesian coordinates
`x`, `y` of the grid, the remaining contour arguments `args`, the unit
circle, and the pivot plot data when "pivots" is given.
"""
function contourData(f::DiskFun, varargin...)
    return _diskfun_contourData(f, varargin...)
end
contourData(xx::AbstractArray{<:Number}, yy::AbstractArray{<:Number}, f::DiskFun, varargin...) =
    _diskfun_contourData(xx, yy, f, varargin...)

function _diskfun_contourData(f, varargin...; kind = "contour", holdState::Bool = false)
    if f isa DiskFun && isempty(f)
        return MStruct(x = Float64[], y = Float64[], z = Float64[], args = Any[])
    end

    minplotnum = 200
    doPivotPlot = false

    args = Any[varargin...]
    argin = Any[]
    while !isempty(args)
        if _sa_streq(args[1], "numpts") # If given numpts then use them.
            minplotnum = args[2]
            deleteat!(args, 1:2)
        elseif _sa_streq(args[1], "pivots") # If the pivots are to be plotted
            doPivotPlot = true
            if length(args) < 2
                cheb_error("CHEBFUN:DISKFUN:$kind:pivotStyle", "Pivot style undefined.")
            end
            kind == "contourf" && cheb_error("CHEBFUN:DISKFUN:contourf:pivotstyle",
                "Pivots cannot be plotted with 'contourf'. Use 'contour' instead.")
            push!(argin, args[2] isa Symbol ? String(args[2]) : args[2])
            deleteat!(args, 1:2)
        else
            push!(argin, popfirst!(args))
        end
    end
    numargs = length(argin)

    if doPivotPlot && f isa DiskFun   # Do pivot plot.
        if !isempty(argin) && argin[1] isa AbstractString && length(argin[1]) < 5
            pivotData = plotData(f, argin...; holdState)
            # MATLAB calls the contour method again after consuming numpts.
            data = _diskfun_contourData(f, argin[2:end]...; kind)
            data.pivots = pivotData
            return data
        end
    end

    if _sa_isnumericarg(f)
        if numargs >= 2 && _sa_isnumericarg(argin[1]) && argin[2] isa DiskFun
            xx = f
            yy = argin[1]
            f = argin[2]
            argin = argin[3:end]
            vals = feval(f, xx, yy, "polar")
        else
            cheb_error("CHEBFUN:DISKFUN:$kind:badInputs", "Unrecognised input arguments.")
        end
    elseif f isa DiskFun
        dom = f.domain
        if numargs >= 2 && argin[1] isa DiskFun && argin[2] isa DiskFun
            xx = f
            yy = argin[1]
            f = argin[2]
            argin = argin[3:end]

            if !domainCheck(xx, yy)
                cheb_error("CHEBFUN:DISKFUN:$kind:domains",
                           "Domains of DISKFUN objects are not consistent.")
            end

            x = linspace(dom[1], dom[2], minplotnum)
            y = linspace(dom[3], dom[4], minplotnum)
            mxx, myy = _sa_meshgrid(x, y)
            xx = feval(xx, mxx, myy, "polar")
            yy = feval(yy, mxx, myy, "polar")
            xx, yy = _diskfun_cart2pol(xx, yy)
            vals = feval(f, xx, yy, "polar")
        elseif numargs == 2 || (numargs > 2 && !(argin[1] isa DiskFun))
            x = linspace(dom[1], dom[2], minplotnum)
            y = linspace(dom[3], dom[4], minplotnum)
            xx, yy = _sa_meshgrid(x, y)
            vals = feval(f, xx, yy, "polar")
        elseif numargs == 0 || (numargs > 0 && _sa_isnumericarg(argin[1]))
            x = linspace(dom[1], dom[2], minplotnum)
            y = linspace(dom[3], dom[4], minplotnum)
            xx, yy = _sa_meshgrid(x, y)
            vals = feval(f, xx, yy, "polar")
        else
            cheb_error("CHEBFUN:DISKFUN:$kind:inputs1", "Unrecognised input arguments.")
        end
    else
        cheb_error("CHEBFUN:DISKFUN:$kind:inputs2", "Unrecognised input arguments.")
    end

    # [X, Y] = pol2cart(xx, yy)
    X = yy .* cos.(xx)
    Y = yy .* sin.(xx)
    cx = real.(exp.(1im .* pi .* linspace(-1, 1, 101)))
    cy = imag.(exp.(1im .* pi .* linspace(-1, 1, 101)))
    return MStruct(x = X, y = Y, z = vals, args = argin, pivots = nothing,
                   circleX = cx, circleY = cy, axis = [-1.0, 1.0, -1.0, 1.0])
end

"""
    data = plotcoeffs2Data(f::DiskFun)

Data of PLOTCOEFFS2(F) for a DISKFUN (port of the data part of
@diskfun/plotcoeffs2.m): the absolute values of the 2D Fourier-Chebyshev
coefficients on the grid of wave numbers (rows) and Chebyshev degrees
(columns).
"""
function plotcoeffs2Data(f::DiskFun)
    X = abs.(_sa_asmat(coeffs2(f))) # Absolute value of coefficients.
    m, n = size(X)
    wavem = 1:size(X, 1)
    waven = -ceil(Int, (n - 1) / 2):floor(Int, (n - 1) / 2)
    xx, yy = _sa_meshgrid(waven, wavem)
    return MStruct(x = xx, y = yy, z = X, zscale = "log")
end

"""
    data = waterfallData(f::DiskFun, ...)

Data of WATERFALL(F) for a DISKFUN (port of the data part of
@diskfun/waterfall.m): the waterfall data of F(theta, r) on
[-pi, pi] x [-1, 1] (see SEPARABLEAPPROX waterfall).
"""
function waterfallData(f::DiskFun, varargin...)
    f = cart2pol(f, "cdr")
    return waterfallData(f, varargin...)
end

# Arrow locations on the disk (MATLAB subfunction diskpts of quiver.m).
function _diskfun_diskpts(numpts)
    n = floor(Int, numpts / sqrt(3))

    dr = 1 / n

    th = trigpts(6, [-pi, pi])
    xx = vcat(0.0, dr .* cos.(th))
    yy = vcat(0.0, dr .* sin.(th))

    for k in 2:n
        th = trigpts(3 * (2 * k - 1), [-pi, pi])
        xx = vcat(xx, dr * k .* cos.(th))
        yy = vcat(yy, dr * k .* sin.(th))
    end
    return xx, yy
end

"""
    data = quiverData(F::DiskFun, G::DiskFun, ...)
    data = quiverData(x, y, F::DiskFun, G::DiskFun, ...)
    data = quiverData(F::DiskFunv, ...)
    data = quiverData(x, y, F::DiskFunv, ...)
    data = quiverData(..., "numpts", n)

Data of QUIVER for DISKFUN/DISKFUNV objects (port of the data parts of
@diskfun/quiver.m and @diskfunv/quiver.m): the arrow locations (x, y)
(default: points on concentric circles of the disk, `numpts` = 30), the
arrow components (u, v) (Cartesian evaluation), and the unit circle.
"""
function quiverData(F::DiskFun, G::DiskFun, varargin...)
    return _diskfun_quiverData(nothing, nothing, F, G, varargin...)
end
quiverData(xx::Union{Number,AbstractArray{<:Number}}, yy::Union{Number,AbstractArray{<:Number}}, F::DiskFun, G::DiskFun,
           varargin...) = _diskfun_quiverData(xx, yy, F, G, varargin...)
# Specialize the intersection with the shared SeparableApprox array method.
quiverData(xx::AbstractArray{<:Number}, yy::AbstractArray{<:Number}, F::DiskFun, G::DiskFun,
           varargin...) = _diskfun_quiverData(xx, yy, F, G, varargin...)
quiverData(F::DiskFunv, varargin...) =
    isempty(F) ? MStruct() : _diskfun_quiverData(nothing, nothing, F.components[1], F.components[2], varargin...)
quiverData(xx::Union{Number,AbstractArray{<:Number}}, yy::Union{Number,AbstractArray{<:Number}}, F::DiskFunv, varargin...) =
    isempty(F) ? MStruct() : _diskfun_quiverData(xx, yy, F.components[1], F.components[2], varargin...)

function _diskfun_quiverData(xx, yy, F::DiskFun, G::DiskFun, varargin...)
    numpts = 30
    if isempty(F)
        return MStruct()
    end
    args = Any[varargin...]
    argin = Any[]
    while !isempty(args)
        if _sa_streq(args[1], "numpts")
            numpts = args[2]
            deleteat!(args, 1:2)
        else
            push!(argin, popfirst!(args))
        end
    end
    if xx === nothing
        xx, yy = _diskfun_diskpts(numpts)
    end
    vals1 = feval(F, xx, yy, "cart")
    vals2 = feval(G, xx, yy, "cart")
    th = collect(linspace(-pi, pi, 200))
    r = exp.(1im .* th)
    return MStruct(x = xx, y = yy, u = vals1, v = vals2, options = argin,
                   circleX = real(r), circleY = imag(r))
end

"""
    quiver3Data(f::DiskFun, ...)

QUIVER3 is not supported for diskfuns: an error (port of @diskfun/quiver3.m).
"""
quiver3Data(f::DiskFun) =
    cheb_error("CHEBFUN:DISKFUN:QUIVER3:fail", "Quiver3 is not supported for diskfuns.")
quiver3Data(f::DiskFun, F, varargin...) = quiver3Data(f)
