# Port of @deltafun/plotData.m (data only; the purely graphical plot.m and
# plotcoeffs.m are not ported here -- plotting is the plotting component).

"""
    data = plotData(f::DeltaFun)
    data = plotData(f, g)        # f or g a DeltaFun (deltas of f are ignored)
    data = plotData(f, g, h)     # all delta functions are ignored

Port of @deltafun/plotData.m: the plot data of the funPart (an MStruct) with
the extra fields `xDeltas`, `yDeltas` and `yDeltaBase` describing the
(zeroth order) delta functions.
"""
function plotData(f::DeltaFun)
    data = plotData(f.funPart)
    xDelta, yDelta, yBase = _deltafun_getDeltaData(f)
    return _deltafun_setDeltaData(data, xDelta, yDelta, yBase)
end

function _deltafun_plotData2(f, g)
    # PLOT(F, G)
    xDelta = Float64[]
    yDelta = Float64[]
    yBase = Float64[]

    # Make sure f has no delta functions.
    if f isa DeltaFun
        if !isempty(f.deltaMag)
            cheb_warn("CHEBFUN:DELTAFUN:plot:deltas", "Deltas in plot(f, g) are ignored.")
        end
        f = f.funPart
    end

    if g isa DeltaFun
        data = plotData(f, g.funPart)
        xDelta, yDelta, yBase = _deltafun_getDeltaData(g)
        xDelta = feval(f, xDelta)
    else
        data = plotData(f, g)
    end
    return _deltafun_setDeltaData(data, xDelta, yDelta, yBase)
end

function _deltafun_plotData3(f, g, h)
    # PLOT(F, G, H): ignore all delta functions in this case.
    f isa DeltaFun && (f = f.funPart)
    g isa DeltaFun && (g = g.funPart)
    h isa DeltaFun && (h = h.funPart)
    data = plotData(f, g, h)
    return _deltafun_setDeltaData(data, Float64[], Float64[], Float64[])
end

function _deltafun_setDeltaData(data, xDelta, yDelta, yBase)
    # Update data struct with delta functions:
    data = data isa MStruct ? copy(data) : data
    data.xDeltas = xDelta
    data.yDeltas = yDelta
    data.yDeltaBase = yBase
    return data
end

# Extract data for delta function plotting.
function _deltafun_getDeltaData(f::DeltaFun)
    # Initialize empty data:
    xData = Float64[]
    yData = Float64[]
    yBase = Float64[]

    # Handle delta functions (Derivatives of Delta-functions are not plotted):
    if !isempty(f.deltaLoc)
        # Remove higher derivatives of delta-functions from f:
        f = copy(f)
        f.deltaMag = f.deltaMag[1:1, :]
        f = simplifyDeltas(f)
        if !(f isa DeltaFun)
            # No zeroth order delta functions, return:
            return xData, yData, yBase
        else
            # There are delta functions, prepare data for plotting:
            xData = copy(f.deltaLoc)
            # f.deltaMag is necessarily a row vector by now.
            yData = vec(f.deltaMag)
            # The starting base for a delta function:
            yBase = vec([feval(f.funPart, f.deltaLoc);])
        end
    end
    return xData, yData, yBase
end

# Dispatch: DELTAFUN is superior, so any call with a DeltaFun argument comes
# here.  Methods are written for the concrete classicfun types to stay more
# specific than generic classicfun methods.
plotData(f::DeltaFun, g::DeltaFun) = _deltafun_plotData2(f, g)
for T in (:BndFun, :UnbndFun)
    @eval begin
        plotData(f::DeltaFun, g::$T) = _deltafun_plotData2(f, g)
        plotData(f::$T, g::DeltaFun) = _deltafun_plotData2(f, g)
        plotData(f::DeltaFun, g::$T, h::Fun) = _deltafun_plotData3(f, g, h)
        plotData(f::$T, g::DeltaFun, h::Fun) = _deltafun_plotData3(f, g, h)
    end
    for S in (:BndFun, :UnbndFun)
        @eval plotData(f::$T, g::$S, h::DeltaFun) = _deltafun_plotData3(f, g, h)
    end
end
plotData(f::DeltaFun, g::DeltaFun, h::Fun) = _deltafun_plotData3(f, g, h)
