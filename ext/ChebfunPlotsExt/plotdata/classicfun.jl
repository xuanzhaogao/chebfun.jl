"""
    plotData(f::BndFun, g=nothing, h=nothing)

Port of @bndfun/plotData.m: data (an MStruct) for plotting `f` (or `f`
against `g`, or a 3D plot of `f`, `g`, `h`).
"""
function plotData(f::BndFun, g = nothing, h = nothing)
    if g === nothing || (g isa AbstractArray && isempty(g))
        # PLOT(F):
        data = plotData(f.onefun)
        # Map the 'x' data using the BNDFUN map
        data.xLine = f.mapping.For(data.xLine)
        data.xPoints = f.mapping.For(data.xPoints)
        # Get the jump data
        data.xJumps = [f.domain[1]; NaN; f.domain[2]]
        data.yJumps = _classicfun_getJumps(f, data.yLine)
        data.xLim = copy(f.domain)
    elseif h === nothing
        # PLOT(F, G):
        data = plotData(f.onefun, g.onefun)
        data.xJumps = _classicfun_getJumps(f, data.xLine)
        data.yJumps = _classicfun_getJumps(g, data.yLine)
    else
        # PLOT3(F, G, H):
        data = plotData(f.onefun, g.onefun, h.onefun)
        data.xJumps = _classicfun_getJumps(f, data.xLine)
        data.yJumps = _classicfun_getJumps(g, data.yLine)
        data.zJumps = _classicfun_getJumps(h, data.zLine)
    end
    return data
end

# Get the jumps in a FUN; jumps at infinite end values are replaced by the
# neighbouring line values.
function _classicfun_getJumps(f, fLine)
    lvalF = copy(Matrix(rowmat(get(f, :lval))))
    rvalF = copy(Matrix(rowmat(get(f, :rval))))
    fLine = floatmat(fLine)
    T = promote_type(eltype(lvalF), eltype(rvalF), eltype(fLine))
    lvalF = Matrix{T}(lvalF)
    rvalF = Matrix{T}(rvalF)
    ind = vec(isinf.(lvalF))
    lvalF[1, ind] = fLine[2, ind]
    ind = vec(isinf.(rvalF))
    rvalF[1, ind] = fLine[end-1, ind]
    myNaN = fill(NaN, size(lvalF))
    return [lvalF; myNaN; rvalF]
end

"""
    plotData(f::UnbndFun, g=nothing, h=nothing)

Port of @unbndfun/plotData.m: data (an MStruct) for plotting `f` (or `f`
against `g`, or a 3D plot of `f`, `g`, `h`).
"""
function plotData(f::UnbndFun, g = nothing, h = nothing)
    if g === nothing || (g isa AbstractArray && isempty(g))
        # PLOT(F):
        data = plotData(f.onefun)

        # Map the 'x' data using the UNBNDFUN map:
        data.xLine = f.mapping.For(data.xLine)
        data.xPoints = f.mapping.For(data.xPoints)
        data.xLim = f.mapping.For(Float64.(collect(data.xLim)))

        # Choose a window size:
        xLimWindow = Float64.(collect(get(f, :domain)))
        windowSize = 10
        if all(isinf, xLimWindow)
            center = 0
            if isinf(xLimWindow[1])
                xLimWindow[1] = center - windowSize
            end
            if isinf(xLimWindow[2])
                xLimWindow[2] = center + windowSize
            end
        elseif isinf(xLimWindow[1])
            xLimWindow[1] = xLimWindow[2] - windowSize
        else
            xLimWindow[2] = xLimWindow[1] + windowSize
        end

        # Set the y limits based on the values inside the window:
        mask = (data.xLine .> data.xLim[1]) .& (data.xLine .< data.xLim[2])
        # (As in MATLAB, the logical mask selects from the first column.)
        yLine = floatmat(data.yLine)
        ym = yLine[:, 1][vec(mask)]
        data.yLim = [mmin(ym), mmax(ym)]

        # Set the x limits:
        xLim = copy(data.xLim)
        if isfinite(xLim[1])
            xLim[1] = (xLim[1] + xLimWindow[1]) / 2
        else
            xLim[1] = mmax([xLim[1], xLimWindow[1]])
        end
        if isfinite(xLim[2])
            xLim[2] = (xLim[2] + xLimWindow[2]) / 2
        else
            xLim[2] = mmin([xLim[2], xLimWindow[2]])
        end
        data.xLim = xLim

        # Get the jump data:
        data.xJumps = [f.domain[1]; NaN; f.domain[2]]
        data.yJumps = _classicfun_getJumps(f, data.yLine)
        data.defaultXLim = 0
    elseif h === nothing || (h isa AbstractArray && isempty(h))
        # PLOT(F, G):
        data = plotData(f.onefun, g.onefun)
        data.xJumps = _classicfun_getJumps(f, data.xLine)
        data.yJumps = _classicfun_getJumps(g, data.yLine)
    else
        # PLOT3(F, G, H):
        data = plotData(f.onefun, g.onefun, h.onefun)
        data.xJumps = _classicfun_getJumps(f, data.xLine)
        data.yJumps = _classicfun_getJumps(g, data.yLine)
        data.zJumps = _classicfun_getJumps(h, data.zLine)
    end
    return data
end
