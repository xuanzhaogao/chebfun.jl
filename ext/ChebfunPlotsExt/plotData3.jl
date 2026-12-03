function plotData(f::ChebFun, g::ChebFun, h::ChebFun)
    data = _chebfun_plotData_init()

    # PLOT(F, G, H)

    # Initialise z storage:
    data.zLine = zeros(0, 0)
    data.zPoints = zeros(0, 0)
    data.zJumps = zeros(0, 0)

    # Overlap the CHEBFUN objects:
    f, g = overlap(f, g)
    g, h = overlap(g, h)
    h, f = overlap(h, f)

    # Loop over each FUN for Line and Points data:
    nFuns = length(f.funs)
    myNaN = zeros(1, 0)
    for k in 1:nFuns
        # Get the data from the FUN objects:
        dataNew = copy(plotData(f.funs[k], g.funs[k], h.funs[k]))

        if !isfield(dataNew, :xDeltas)
            dataNew.xDeltas = zeros(0, 0)
            dataNew.yDeltas = zeros(0, 0)
        end

        data.xLim = _plim(dataNew.xLim, data.xLim)
        data.yLim = _plim(dataNew.yLim, data.yLim)

        myNaN = fill(NaN, 1, size(_pmat(dataNew.yLine), 2))  # Array of NaNs.
        # Insert a NaN (or array of NaNs) and append new data to array:
        data.xLine = _pvcat(data.xLine, myNaN, dataNew.xLine)
        data.yLine = _pvcat(data.yLine, myNaN, dataNew.yLine)
        data.zLine = _pvcat(data.zLine, myNaN, dataNew.zLine)
        data.xPoints = _pvcat(data.xPoints, myNaN, dataNew.xPoints)
        data.yPoints = _pvcat(data.yPoints, myNaN, dataNew.yPoints)
        data.zPoints = _pvcat(data.zPoints, myNaN, dataNew.zPoints)
    end

    # Return NaNs if there are no jumps:
    data.xJumps = myNaN
    data.yJumps = myNaN
    data.zJumps = myNaN

    # Loop over each FUN for Jumps data:
    for k in 1:(nFuns-1)
        # Append [oldData, NaN, rval_k, lval_{k+1}]:
        data.xJumps = _pvcat(data.xJumps, myNaN, rowmat(get(f.funs[k], :rval)),
                             rowmat(get(f.funs[k+1], :lval)))
        data.yJumps = _pvcat(data.yJumps, myNaN, rowmat(get(g.funs[k], :rval)),
                             rowmat(get(g.funs[k+1], :lval)))
        data.zJumps = _pvcat(data.zJumps, myNaN, rowmat(get(h.funs[k], :rval)),
                             rowmat(get(h.funs[k+1], :lval)))
    end
    return data
end
