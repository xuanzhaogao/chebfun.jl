# Port of @chebfun/plotData.m.

# MATLAB data as a matrix (vectors are columns, scalars 1x1, [] 0x0).
_pmat(x::AbstractMatrix) = x
_pmat(x::AbstractVector) = reshape(x, :, 1)
_pmat(x::Number) = fill(x, 1, 1)
_pmat(::Nothing) = zeros(0, 0)

# MATLAB [A; B; C] for plot data (empty 0x0 parts are skipped, as in MATLAB).
function _pvcat(parts...)
    ps = [_pmat(p) for p in parts]
    ps = [p for p in ps if !(size(p, 1) == 0 && size(p, 2) == 0)]
    isempty(ps) && return zeros(0, 0)
    return reduce(vcat, ps)
end

# Remove row `i` (or the rows `i`) of a MATLAB data array.
function _pdelrows(x, i)
    x = _pmat(x)
    keep = setdiff(1:size(x, 1), i)
    return x[keep, :]
end

_pfieldor(s::MStruct, k::Symbol, default) = isfield(s, k) ? getproperty(s, k) : default

# MATLAB ~isreal(x) for plot data (complex data with nonzero imaginary part).
_pcomplex(x) = x isa AbstractArray ? !isreal(x) : !isreal(x)

# MATLAB min/max of the first entries of two limit vectors (NaNs ignored).
_plim(new, old) = [mmin(Float64(real(new[1])), old[1]), mmax(Float64(real(new[2])), old[2])]

"""
    data = plotData(f::ChebFun)
    data = plotData(f::ChebFun, g::ChebFun)
    data = plotData(f::ChebFun, g::ChebFun, h::ChebFun)

Port of @chebfun/plotData.m: useful data values for plotting a CHEBFUN (an
MStruct).  `data.xLine`, `data.yLine` are for plotting smooth curves,
`data.xPoints`, `data.yPoints` the `(x, f(x))` data used to represent `f`, and
`data.xJumps`, `data.yJumps` the connections between discontinuous pieces
(pieces are separated by rows of NaNs, and the line data start with a NaN row,
as in MATLAB).  `data.xDeltas`, `data.yDeltas`, `data.yDeltaBase` describe the
delta functions, `data.xLim`, `data.yLim` suggested axis limits and
`data.defaultXLim`, `data.defaultYLim` whether the default (automatic)
limits should be used.  With `g` (`plot(f, g)`) the x-data come from `f` and
the y-data from `g` (both real); with `g` and `h` (`plot3(f, g, h)`) there
are also `zLine`, `zPoints` and `zJumps`.  All data are matrices (one column
per column of `f`).
"""
function plotData(f::ChebFun)
    # Initialise the output structure:
    data = _chebfun_plotData_init()

    # PLOT(F)

    # Loop over each FUN for Line and Points data:
    nFuns = length(f.funs)

    for k in 1:nFuns
        # Get the data from the FUN:
        dataNew = copy(plotData(f.funs[k]))

        if !isfield(dataNew, :xDeltas)
            dataNew.xDeltas = NaN
            dataNew.yDeltas = NaN
            dataNew.yDeltaBase = NaN
        end

        data.xLim = _plim(dataNew.xLim, data.xLim)
        data.yLim = _plim(dataNew.yLim, data.yLim)

        if k == 1
            dataNew.xJumps = _pdelrows(dataNew.xJumps, 1)
            dataNew.yJumps = _pdelrows(dataNew.yJumps, 1)
        end

        if k == nFuns
            dataNew.xJumps = _pdelrows(dataNew.xJumps, size(_pmat(dataNew.xJumps), 1))
            dataNew.yJumps = _pdelrows(dataNew.yJumps, size(_pmat(dataNew.yJumps), 1))
        end

        if _pcomplex(dataNew.yLine)
            # Deal with complex-valued functions:

            # Assign x to be the real part, and y to be the imaginary part:
            dataNew.xLine = real.(dataNew.yLine)
            dataNew.yLine = imag.(dataNew.yLine)
            dataNew.xPoints = real.(dataNew.yPoints)
            dataNew.yPoints = imag.(dataNew.yPoints)
            dataNew.xJumps = real.(dataNew.yJumps)
            dataNew.yJumps = imag.(dataNew.yJumps)
        end

        # Insert a NaN (or array of NaNs) and append new data to array:
        xNaN = fill(NaN, 1, size(_pmat(dataNew.xLine), 2))  # Array of NaNs.
        yNaN = fill(NaN, 1, size(_pmat(dataNew.yLine), 2))  # Array of NaNs.

        data.xLine = _pvcat(data.xLine, xNaN, dataNew.xLine)
        data.yLine = _pvcat(data.yLine, yNaN, dataNew.yLine)
        data.xPoints = _pvcat(data.xPoints, xNaN, dataNew.xPoints)
        data.yPoints = _pvcat(data.yPoints, yNaN, dataNew.yPoints)
        data.xJumps = _pvcat(data.xJumps, dataNew.xJumps)
        data.yJumps = _pvcat(data.yJumps, dataNew.yJumps)

        data.xDeltas = _pvcat(data.xDeltas, dataNew.xDeltas)
        data.yDeltas = _pvcat(data.yDeltas, dataNew.yDeltas)
        data.yDeltaBase = _pvcat(data.yDeltaBase, dataNew.yDeltaBase)

        data.defaultXLim = data.defaultXLim & Int(dataNew.defaultXLim)
        data.defaultYLim = data.defaultYLim & Int(dataNew.defaultYLim)
    end
    return data
end

function plotData(f::ChebFun, g::ChebFun)
    data = _chebfun_plotData_init()

    # PLOT(F, G)
    f, g = overlap(f, g)

    # Loop over each FUN for Line and Points data:
    nFuns = length(f.funs)

    for k in 1:nFuns
        # Get the data from the FUN objects:
        dataNew = copy(plotData(f.funs[k], g.funs[k]))

        if !isfield(dataNew, :xDeltas)
            dataNew.xDeltas = zeros(0, 0)
            dataNew.yDeltas = zeros(0, 0)
            dataNew.yDeltaBase = zeros(0, 0)
        end

        data.xLim = _plim(dataNew.xLim, data.xLim)
        data.yLim = _plim(dataNew.yLim, data.yLim)

        # Discard the unnecessary jump data:
        if k == 1
            dataNew.xJumps = _pdelrows(dataNew.xJumps, 1)
            dataNew.yJumps = _pdelrows(dataNew.yJumps, 1)
        end

        if k == nFuns
            dataNew.xJumps = _pdelrows(dataNew.xJumps, size(_pmat(dataNew.xJumps), 1))
            dataNew.yJumps = _pdelrows(dataNew.yJumps, size(_pmat(dataNew.yJumps), 1))
        end

        # Array of NaNs:
        xNaN = fill(NaN, 1, size(_pmat(dataNew.xLine), 2))
        yNaN = fill(NaN, 1, size(_pmat(dataNew.yLine), 2))

        # Insert a NaN (or array of NaNs) and append new data to array:
        data.xLine = _pvcat(data.xLine, xNaN, dataNew.xLine)
        data.yLine = _pvcat(data.yLine, yNaN, dataNew.yLine)
        data.xPoints = _pvcat(data.xPoints, xNaN, dataNew.xPoints)
        data.yPoints = _pvcat(data.yPoints, yNaN, dataNew.yPoints)
        data.xJumps = _pvcat(data.xJumps, dataNew.xJumps)
        data.yJumps = _pvcat(data.yJumps, dataNew.yJumps)
        data.xDeltas = _pvcat(data.xDeltas, dataNew.xDeltas)
        data.yDeltas = _pvcat(data.yDeltas, dataNew.yDeltas)
        data.yDeltaBase = _pvcat(data.yDeltaBase, dataNew.yDeltaBase)

        data.defaultXLim = data.defaultXLim & Int(dataNew.defaultXLim)
        data.defaultYLim = data.defaultYLim & Int(dataNew.defaultYLim)
    end
    return data
end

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

function _chebfun_plotData_init()
    return MStruct(xLine = zeros(0, 0), yLine = zeros(0, 0), xPoints = zeros(0, 0),
                   yPoints = zeros(0, 0), xJumps = zeros(0, 0), yJumps = zeros(0, 0),
                   xDeltas = zeros(0, 0), yDeltas = zeros(0, 0), yDeltaBase = zeros(0, 0),
                   xLim = [Inf, -Inf], yLim = [Inf, -Inf], defaultXLim = 1,
                   defaultYLim = 1)
end
