# Plotting data of SINGFUNs.  Ports of @singfun/plotData.m and
# plotregionData.m.  (plot.m, plot3.m and plotcoeffs.m are purely graphical
# and belong to the plotting component.)

"""
    plotData(f::SingFun, g=nothing, h=nothing)

Port of @singfun/plotData.m: the plotting data of the smooth part(s),
scaled by the singular factors, with y limits chosen to cut off blowing-up
ends.  Returns an MStruct (fields as the SMOOTHFUN plotData).
"""
function plotData(f::SingFun, g = nothing, h = nothing)
    if g === nothing && h === nothing
        data = plotData(f.smoothPart)
        singMask = f.exponents .< 0
    elseif h === nothing
        f = singfun(f)
        g = singfun(g)
        data = plotData(f.smoothPart, g.smoothPart)
        singMask = g.exponents .< 0
    else
        f = singfun(f)
        g = singfun(g)
        h = singfun(h)
        data = plotData(f.smoothPart, g.smoothPart, h.smoothPart)
        singMask = h.exponents .< 0
    end
    data = copy(data)

    # Scale the data by the singular factors:
    scaleData = (x, y, exps) -> y .* fdpow(1 .+ x, exps[1]) .* fdpow(1 .- x, exps[2])
    if g === nothing
        data.yLine = scaleData(data.xLine, data.yLine, f.exponents)
        data.yPoints = scaleData(data.xPoints, data.yPoints, f.exponents)
    end
    if g isa SingFun
        data.xLine = scaleData(data.fGrid.xLine, data.xLine, f.exponents)
        data.xPoints = scaleData(data.fGrid.xPoints, data.xPoints, f.exponents)
        data.yLine = scaleData(data.gGrid.xLine, data.yLine, g.exponents)
        data.yPoints = scaleData(data.gGrid.xPoints, data.yPoints, g.exponents)
    end
    if h isa SingFun
        data.zLine = scaleData(data.hGrid.xLine, data.zLine, h.exponents)
        data.zPoints = scaleData(data.hGrid.xPoints, data.zPoints, h.exponents)
    end

    # y limits:
    data.yLim = _singfun_getYLimits(data.yLine, f.exponents)
    if any(singMask)
        data.defaultYLim = 0
    end

    # x limits (cut off the blowing-up ends):
    yLine = vec(data.yLine)
    if singMask[1]
        if yLine[2] > 0
            idxl = findfirst(<=(data.yLim[2]), yLine)
        else
            idxl = findfirst(>=(data.yLim[1]), yLine)
        end
        idxl = max(floor(Int, (3 / 5) * idxl), 1)
        xLim = isfield(data, :xLim) && !_isemptyval(data.xLim) ? copy(collect(Float64, data.xLim)) : [0.0]
        xLim[1] = data.xLine[idxl]
        data.xLim = xLim
    end
    if singMask[2]
        if yLine[end-1] > 0
            idxr = findlast(<=(data.yLim[2]), yLine)
        else
            idxr = findlast(>=(data.yLim[1]), yLine)
        end
        idxr = idxr + floor(Int, (2 / 5) * (length(yLine) - idxr)) + 1
        if idxr > length(data.xLine)
            idxr = length(data.xLine)
        end
        xLim = isfield(data, :xLim) && !_isemptyval(data.xLim) ? copy(collect(Float64, data.xLim)) : [0.0]
        length(xLim) < 2 && (xLim = [xLim; zeros(2 - length(xLim))])
        xLim[2] = data.xLine[idxr]
        data.xLim = xLim
    end
    return data
end

# Port of the subfunction getYLimits of plotData.m.
function _singfun_getYLimits(vals, exps)
    vals = vec(vals)
    vals = vals[isfinite.(vals)]
    len = length(vals)
    mask = trues(len)
    if exps[1] < 0
        scl = min(-0.2 * exps[1], 0.5)
        numChuck = max(ceil(Int, scl * len), 5)
        mask[1:min(numChuck, len)] .= false
    end
    if exps[2] < 0
        scl = min(-0.2 * exps[2], 0.5)
        numChuck = max(ceil(Int, scl * len), 5)
        mask[max(len - numChuck + 1, 1):end] .= false
    end
    masked = vals[mask]
    sd = std(masked)
    bot = max(minimum(vals), minimum(masked) - sd)
    top = min(maximum(vals), maximum(masked) + sd)
    return [bot, top]
end

"""Port of @singfun/plotregionData.m (not supported)."""
plotregionData(f::SingFun, varargin...) =
    cheb_error("CHEBFUN:SINGFUN:plotregionData:notSupported",
               "SINGFUN does notsupport PLOTREGIONDATA")
