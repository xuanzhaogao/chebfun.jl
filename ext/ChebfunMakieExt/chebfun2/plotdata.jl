# Plot data of SEPARABLEAPPROX objects: the data parts of
# @separableApprox/plot.m, surf.m, surface.m, contour.m, contourf.m,
# contour3.m, waterfall.m, pivotplot.m, plotcoeffs.m and plotcoeffs2.m.  The
# graphics themselves belong to the plotting component; these functions
# return MStructs with the arrays MATLAB would pass to its plotting
# commands.

"""
    data = surfData(f, ...)
    data = surfData(f, C)            (C: colour matrix)
    data = surfData(x, y, f, ...)    (x, y, f SEPARABLEAPPROX objects)
    data = surfData(f, "numpts", n)

Data of SURF(F) (port of the data part of @separableApprox/surf.m): an
MStruct with fields `x`, `y`, `z` (the surface, evaluated on a `numpts` x
`numpts` (default 200) uniform grid), `C` (colours) and `options` (remaining
plotting options).
"""
function surfData(f::SeparableApprox, varargin...)
    # Empty check:
    isempty(f) && return MStruct(x = Float64[], y = Float64[], z = Float64[], C = Float64[],
                                 options = Any[])

    # How dense to make the samples.
    minPlotNum = 200
    defaultOpts = Any["facecolor", "interp", "edgealpha", 0.5, "edgecolor", "none"]

    # Number of points to plot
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
        # surf(f,...)
        dom = f.domain
        xdata = linspace(dom[1], dom[2], minPlotNum)
        ydata = linspace(dom[3], dom[4], minPlotNum)
        xx, yy = _sa_meshgrid(xdata, ydata)
        C = feval(f, xx, yy)
        # Make some corrections to C for prettier plotting.
        if mnorm(vec(C .- C[1, 1]), Inf) < 1e-10
            # If vals are very close up to round off then the color scale is
            # hugely distorted. This fixes that.
            C = fill(C[1, 1], size(C))
        end
        return MStruct(x = xx, y = yy, z = C, C = C, options = vcat(defaultOpts, argin),
                       xlim = dom[1:2], ylim = dom[3:4])
    elseif nargin > 2
        # surf(x,y,f,...), with x, y, f SEPARABLEAPPROX object
        x = f
        y = argin[1]
        dom = x.domain
        if y isa SeparableApprox
            # Check domains of x and y are the same.
            rectcheck = y.domain
            if any(dom .!= rectcheck)
                cheb_error("CHEBFUN:SEPARABLEAPPROX:surf:domainMismatch",
                           "Domains of SEPARABLEAPPROX objects do not match.")
            end
        end
        xdata = linspace(dom[1], dom[2], minPlotNum)
        ydata = linspace(dom[3], dom[4], minPlotNum)
        xx, yy = _sa_meshgrid(xdata, ydata)
        xv = feval(x, xx, yy)
        yv = feval(y, xx, yy)
        if argin[2] isa SeparableApprox            # surf(x,y,f,...)
            vals = feval(argin[2], xx, yy)
            rest = argin[3:end]
            if nargin < 4                         # surf(x,y,f)
                C = vals
            elseif !isempty(rest) && _sa_isnumericarg(rest[1])  # surf(x,y,f,C,...)
                C = rest[1]
                rest = rest[2:end]
            elseif !isempty(rest) && rest[1] isa SeparableApprox  # Colour matrix is a SEPARABLEAPPROX.
                C = feval(rest[1], xx, yy)
                rest = rest[2:end]
            else
                C = vals
            end
            # Make some corrections to C for prettier plotting.
            if mnorm(vec(C .- C[1, 1]), Inf) < 1e-10
                C = fill(C[1, 1], size(C))
            end
            return MStruct(x = xv, y = yv, z = vals, C = C, options = vcat(defaultOpts, rest))
        else
            cheb_error("CHEBFUN:SEPARABLEAPPROX:surf:inputs1",
                       "The third argument should be a SEPARABLEAPPROX" *
                       "if you want to supply SEPARABLEAPPROX data.")
        end
    else  # surf(f,C)
        dom = f.domain
        x = chebfun2((x, y) -> x, dom)
        y = chebfun2((x, y) -> y, dom)
        return surfData(x, y, f, argin[1], argin[2:end]...)
    end
end

"""
    data = surfaceData(f, ...)

Data of SURFACE(F) (port of the data part of @separableApprox/surface.m):
the surface on a 200 x 200 uniform grid and its transpose.
"""
function surfaceData(f::SeparableApprox, varargin...)
    isempty(f) && return MStruct(x = Float64[], y = Float64[], z = Float64[])
    numpts = 200
    dom = f.domain
    # Data points:
    x = linspace(dom[1], dom[2], numpts)
    y = linspace(dom[3], dom[4], numpts)
    xx, yy = _sa_meshgrid(x, y)
    val = feval(f, xx, yy)
    defaultopts = Any["facecolor", "interp", "edgealpha", 0.5, "edgecolor", "none"]
    return MStruct(x = xx, y = yy, z = val, xT = permutedims(xx), yT = permutedims(yy),
                   zT = permutedims(val), options = vcat(defaultopts, Any[varargin...]))
end

"""
    data = contourData(f, ...)
    data = contourData(f, n)              (n contour lines)
    data = contourData(f, v)              (levels v)
    data = contourData(xx, yy, f, ...)    (xx, yy matrices)
    data = contourData(x, y, f, ...)      (x, y SEPARABLEAPPROX objects)
    data = contourData(f, "numpts", n)
    data = contourData(f, "pivots", style)

Data of CONTOUR, CONTOURF and CONTOUR3 (port of the data parts of
@separableApprox/contour.m, contourf.m, contour3.m): an MStruct with the
grid `x`, `y`, the values `z` on it (default a 200 x 200 uniform grid), the
remaining contour arguments `args`, and the pivot locations when
"pivots" is given.
"""
contourData(f, varargin...) = _sa_contourData("contour", f, varargin...)

function _sa_contourData(kind, f, varargin...)
    if f isa SeparableApprox && isempty(f)
        return MStruct(x = Float64[], y = Float64[], z = Float64[], args = Any[])
    end
    # Minimum number of plotting points:
    minplotnum = 200
    doPivotPlot = false
    # Extract from the inputs the user defined options:
    args = Any[varargin...]
    argin = Any[]
    while !isempty(args)
        if _sa_streq(args[1], "numpts")      # If given numpts then use them.
            minplotnum = args[2]
            deleteat!(args, 1:2)
        elseif _sa_streq(args[1], "pivots")  # Should we plot the pivots?
            doPivotPlot = true
            if length(args) < 2
                cheb_error("CHEBFUN:SEPARABLEAPPROX:contour:pivotStyle", "Pivot style undefined.")
            end
            push!(argin, args[2])
            deleteat!(args, 1:2)
        else
            push!(argin, popfirst!(args))
        end
    end
    numargs = length(argin)

    pivotData = nothing
    # Did the user want a plot of the pivot locations?
    if doPivotPlot && f isa SeparableApprox
        if !isempty(argin) && argin[1] isa AbstractString && length(argin[1]) < 5
            # Column, row, pivot plot
            pivotData = plotData(f, argin[1])
            argin = argin[2:end]
            numargs = length(argin)
        end
    end

    if _sa_isnumericarg(f)
        # CONTOUR(xx, yy, F,...)
        if numargs >= 2 && _sa_isnumericarg(argin[1]) && argin[2] isa SeparableApprox
            # Extract inputs:
            xx = f
            yy = argin[1]
            f = argin[2]
            argin = argin[3:end]
            # Evaluate separableApprox:
            vals = feval(f, xx, yy)
        else
            cheb_error("CHEBFUN:SEPARABLEAPPROX:contour:badInputs", "Unrecognised input arguments.")
        end
    elseif f isa SeparableApprox
        dom = f.domain
        if numargs >= 2 && argin[1] isa SeparableApprox && argin[2] isa SeparableApprox
            # CONTOUR plot on a surface.
            # Extract inputs:
            xx = f
            yy = argin[1]
            f = argin[2]
            argin = argin[3:end]
            # Check CONTOUR objects are on the same domain.
            if !domainCheck(xx, yy) || (kind == "contourf" && !domainCheck(yy, f))
                cheb_error("CHEBFUN:SEPARABLEAPPROX:contour:domains",
                           "Domains of SEPARABLEAPPROX objects are not consistent.")
            end
            # Evaluate f on equally spaced grid:
            x = linspace(dom[1], dom[2], minplotnum)
            y = linspace(dom[3], dom[4], minplotnum)
            mxx, myy = _sa_meshgrid(x, y)
            xx = feval(xx, mxx, myy)
            yy = feval(yy, mxx, myy)
            # CONTOURF samples the field before mapping the grid.
            vals = kind == "contourf" ? feval(f, mxx, myy) : feval(f, xx, yy)
        elseif numargs == 0 || (numargs > 0 && !(argin[1] isa SeparableApprox))
            # CONTOUR(f)
            # Evaluate at equally spaced grid:
            x = linspace(dom[1], dom[2], minplotnum)
            y = linspace(dom[3], dom[4], minplotnum)
            xx, yy = _sa_meshgrid(x, y)
            vals = feval(f, xx, yy)
        else
            cheb_error("CHEBFUN:SEPARABLEAPPROX:contour:inputs1", "Unrecognised input arguments.")
        end
    else
        cheb_error("CHEBFUN:SEPARABLEAPPROX:contour:inputs2", "Unrecognised input arguments.")
    end
    return MStruct(x = xx, y = yy, z = vals, args = argin, pivots = pivotData)
end

"""
    data = plotData(f::SeparableApprox)          (surface, or phase portrait if complex)
    data = plotData(f, "zebra")
    data = plotData(f, S)                       (S a line spec: pivot plot)

Data of PLOT(F) (port of the data part of @separableApprox/plot.m).  With a
line specification string S (fewer than 5 characters) the data of the
column, row and pivot plot: the domain rectangle, the axis, the pivot
locations, the marker/line style and the row and column lines through the
pivots.  Otherwise the surface data (see `surfData`), or for complex f the
phase portrait data on a 500 x 500 grid (`angle(-f)`).
"""
function plotData(f::SeparableApprox, varargin...)
    if !isempty(varargin)
        # See if first set of option makes it a pivot plot.
        s = varargin[1]
        if s isa AbstractString && length(s) < 5
            ## Column, row, pivot plot
            # Only option with <=3 letters is a colour, marker, line
            ll = [m.match for m in eachmatch(r"[-:.]+", s)]
            cc = [m.match for m in eachmatch(r"[bgrcmykw]", s)]       # color
            mm = [m.match for m in eachmatch(r"[.ox+*sdv^<>ph]", s)]  # marker
            if !isempty(ll)
                if lowercase(ll[1]) == "."
                    # so we have . first. Don't plot a line.
                    ll = String[]
                elseif lowercase(ll[1]) == ".-"
                    # so we have . first. Don't plot a line.
                    ll[1] = "-"
                end
            end
            plotline = !isempty(ll)  # plot row and col pivot lines?
            isempty(mm) && (mm = ["."])
            isempty(cc) && (cc = ["b"])
            # Plot the crosses and pivots on domain.
            dom = f.domain
            x = dom[1]
            y = dom[3]
            w = dom[2] - dom[1]
            ht = dom[4] - dom[3]
            # Calculate boundary of plotting region.
            sw = dom[1] - w / 4
            se = dom[2] + w / 4
            nw = dom[3] - ht / 4
            ne = dom[4] + ht / 4
            crosses = f.pivotLocations
            data = MStruct(rectangle = [x, y, w, ht], axis = [sw, se, nw, ne],
                           pivots = crosses, marker = mm[1], color = cc[1],
                           lineStyle = plotline ? ll[1] : "none",
                           options = Any[varargin[2:end]...])
            if plotline && !isempty(crosses)
                # Column lines:
                data.colLinesX = permutedims(hcat(crosses[:, 1], crosses[:, 1]))
                data.colLinesY = [nw + ht / 8, ne - ht / 8]
                # Row lines:
                data.rowLinesX = [sw + w / 8, se - w / 8]
                data.rowLinesY = permutedims(hcat(crosses[:, 2], crosses[:, 2]))
            end
            return data
        else
            ## Standard or zebra surface plot
            if s isa AbstractString && s == "zebra"
                data = surfData(f)
                data.zebra = true
                return data
            else
                return surfData(f, varargin...)
            end
        end
    else
        if isreal(f)
            return surfData(f)
        else
            ## Phase Portrait plot
            dom = f.domain
            nx = 500
            ny = 500
            x = linspace(dom[1], dom[2], nx)
            y = linspace(dom[3], dom[4], ny)
            xx, yy = _sa_meshgrid(x, y)
            vals = feval(f, xx, yy)
            return MStruct(x = xx, y = yy, z = zeros(size(xx)), C = angle.(-vals),
                           caxis = [-pi, pi])
        end
    end
end

"""
    data = waterfallData(f)
    data = waterfallData(f, S, "nslices", N)

Data of WATERFALL(F) (port of the data part of @separableApprox/waterfall.m):
the surface on a 200 x 200 grid, or with a line spec S the pivots and the
values of the column and row slices through them.
"""
function waterfallData(f::SeparableApprox, varargin...)
    numpts = 200
    isempty(f) && return MStruct()
    plotOpts = Any[]
    nslices = length(f)
    args = Any[varargin...]
    argin = Any[]
    while !isempty(args)
        if _sa_streq(args[1], "nslices")
            nslices = args[2]
            deleteat!(args, 1:2)
        elseif _sa_streq(args[1], ("color", "marker", "markersize"))
            append!(plotOpts, args[1:2])
            deleteat!(args, 1:2)
        else
            push!(argin, popfirst!(args))
        end
    end
    nslices = min(nslices, length(f))
    dom = f.domain
    if isempty(argin)
        # Standard waterfall plot
        x = linspace(dom[1], dom[2], numpts)
        y = linspace(dom[3], dom[4], numpts)
        xx, yy = _sa_meshgrid(x, y)
        vals = feval(f, xx, yy)
        return MStruct(x = xx, y = yy, z = vals)
    end
    P = f.pivotLocations
    pivotVals = feval(f, P[:, 1], P[:, 2])
    data = MStruct(pivots = P, pivotValues = pivotVals, nslices = nslices, options = plotOpts)
    # Column slices:
    ycol = chebpts(length(f.cols), dom[3:4])
    xx, yy = _sa_meshgrid(P[:, 1], ycol)
    data.colSlicesY = ycol
    data.colSlices = feval(f, xx, yy)[:, 1:nslices]
    # Row slices:
    xrow = chebpts(length(f.rows), dom[1:2])
    xx, yy = _sa_meshgrid(xrow, P[:, 2])
    data.rowSlicesX = xrow
    data.rowSlices = feval(f, xx, yy)[1:nslices, :]
    return data
end

"""
    data = pivotplotData(f)

Data of PIVOTPLOT(F) (port of the data part of @separableApprox/pivotplot.m):
the absolute values of the pivots (plotted on a semilogy or loglog scale).
"""
function pivotplotData(f::SeparableApprox, varargin...)
    if isempty(f)
        cheb_error("CHEBFUN:SEPARABLEAPPROX:pivotplot:empty",
                   "Empty SEPARABLEAPPROX has no pivots to plot")
    end
    scaleTypeLog = any(a -> _sa_streq(a, "loglog"), varargin)
    return MStruct(y = abs.(pivots(f)), loglog = scaleTypeLog)
end

"""
    data = plotcoeffs2Data(f)

Data of PLOTCOEFFS2(F) (port of the data part of
@separableApprox/plotcoeffs2.m): the absolute values of the bivariate
coefficients on their index grid.
"""
function plotcoeffs2Data(f::SeparableApprox)
    X = abs.(_sa_asmat(coeffs2(f)))  # Absolute value of coefficients.
    xx, yy = _sa_meshgrid(1:size(X, 2), 1:size(X, 1))
    return MStruct(x = xx, y = yy, z = X)
end

"""
    data = quiverData(f, g, ...)          (= quiverData([f; g], ...))
    data = quiverData(f, g, S)            (S a scaling or a line spec)
    data = quiverData(x, y, f, g, ...)    (x, y SEPARABLEAPPROX or matrices)
    data = quiverData(..., "numpts", n)

Data of QUIVER(F, G) for two SEPARABLEAPPROX objects (port of the data part
of @separableApprox/quiver.m), forwarding to the CHEBFUN2V quiver data.
"""
function quiverData(f1::SeparableApprox, f2::SeparableApprox, varargin...)
    # Number of points to plot
    args = Any[varargin...]
    argin = Any[]
    numpts = 10
    while !isempty(args)
        if _sa_streq(args[1], "numpts")
            numpts = args[2]
            deleteat!(args, 1:2)
        else
            push!(argin, popfirst!(args))
        end
    end
    nargin = 2 + length(argin)
    if nargin == 2
        # Calls QUIVER([x ; y]) in CHEBFUN2V
        return quiverData(vertcat(f1, f2))
    elseif nargin == 3                         # quiver(f,g,S)
        # 3rd argument should be a stretching parameter, a CHEBFUN2V or linespec.
        if argin[1] isa ChebFun2v              # quiver(x,y,F)
            xx, yy = _sa_quiverLocations(f1, f2, numpts)
            # Call CHEBFUN2V/QUIVER().
            return quiverData(xx, yy, argin[1])
        elseif !(argin[1] isa SeparableApprox) # quiver(x,y,S) or quiver(x,y,'linespec')
            return quiverData(vertcat(f1, f2), argin...)
        else
            cheb_error("CHEBFUN:SEPARABLEAPPROX:quiver:input",
                       "Stretching parameter should not be a SEPARABLEAPPROX object.")
        end
    else
        # Generate new arrow locations.
        xx, yy = _sa_quiverLocations(f1, f2, numpts)
        f3 = argin[1]
        f4 = argin[2]
        if f3 isa SeparableApprox && f4 isa SeparableApprox  # quiver(x,y,f,g,...)
            if any(f1.domain .!= f3.domain)
                cheb_error("CHEBFUN:SEPARABLEAPPROX:quiver:domainCheck",
                           "SEPARABLEAPPROX objects are not on the same domain.")
            end
            return quiverData(xx, yy, vertcat(f3, f4), argin[3:end]...)
        else
            return quiverData(xx, yy, argin[3:end]...)       # quiver(f,g,'linespec')
        end
    end
end

# quiver(x,y,f,g,...) with matrices x, y.
quiverData(f1::AbstractArray, f2::AbstractArray, f3::SeparableApprox, f4::SeparableApprox,
           varargin...) = quiverData(f1, f2, vertcat(f3, f4), varargin...)

# Generate new arrow location if first two inputs are CHEBFUN2 objects.
function _sa_quiverLocations(f1, f2, numpts)
    # Domain Check:
    if !domainCheck(f1, f2)
        cheb_error("CHEBFUN:SEPARABLEAPPROX:quiver:new_data_locations:differentDomains",
                   "SEPARABLEAPPROX objects are not on the same domain.")
    end
    # mesh 'em up for the quiver arrows.
    dom = f1.domain
    x = linspace(dom[1], dom[2], numpts)
    y = linspace(dom[3], dom[4], numpts)
    xx, yy = _sa_meshgrid(x, y)
    # Evaluate at equally space points:
    xx = feval(f1, xx, yy)
    yy = feval(f2, xx, yy)
    return xx, yy
end

"""
    data = quiver3Data(Z, F, ...)          (Z a SEPARABLEAPPROX, F a CHEBFUN2V)
    data = quiver3Data(X, Y, Z, F, ...)
    data = quiver3Data(X, Y, Z, f, g, h)
    data = quiver3Data(..., "numpts", n)

Data of QUIVER3 with SEPARABLEAPPROX data locations (port of the data part
of @separableApprox/quiver3.m), forwarding to the CHEBFUN2V quiver3 data.
"""
function quiver3Data(Z::SeparableApprox, F, varargin...)
    numpts = 20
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
    nargin = 2 + length(argin)
    # Generate new arrow location (use SEPARABLEAPPROX to generate data locations).
    newloc = function (f1)
        dom = f1.domain
        x = linspace(dom[1], dom[2], numpts)
        y = linspace(dom[3], dom[4], numpts)
        xx, yy = _sa_meshgrid(x, y)
        return feval(f1, xx, yy)
    end
    if F isa ChebFun2v                      # quiver(Z,F,...)
        zz = newloc(Z)
        return quiver3Data(zz, F, argin...)
    elseif nargin > 3
        if argin[2] isa ChebFun2v           # quiver(X,Y,Z,F,...)
            xx = newloc(Z)
            yy = newloc(F)
            zz = newloc(argin[1])
            return quiver3Data(xx, yy, zz, argin[2], argin[3:end]...)
        elseif F isa SeparableApprox && argin[1] isa SeparableApprox &&
               argin[2] isa SeparableApprox && (nargin == 4 || !(argin[3] isa SeparableApprox))
            FF = vertcat(vertcat(F, argin[1]), argin[2])
            return quiver3Data(Z, FF)       # call quiver3(Z,F,...)
        elseif nargin > 5 && F isa SeparableApprox && all(a -> a isa SeparableApprox, argin[1:4]) &&
               (nargin == 6 || !(argin[5] isa SeparableApprox))
            FF = vertcat(vertcat(argin[2], argin[3]), argin[4])
            return quiver3Data(Z, F, argin[1], FF, argin[5:end]...)  # call quiver3(X,Y,Z,F,...)
        else
            cheb_error("CHEBFUN:SEPARABLEAPPROX:quiver3:inputs2", "Unrecognised input arguments.")
        end
    else
        cheb_error("CHEBFUN:SEPARABLEAPPROX:quiver3:inputs3", "Unrecognised input arguments.")
    end
end
