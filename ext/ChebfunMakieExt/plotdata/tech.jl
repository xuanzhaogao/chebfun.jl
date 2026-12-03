"""
    data = plotData(f, g=nothing, h=nothing)

Port of @chebtech/plotData.m: the data (an MStruct with xLine, yLine,
xPoints, yPoints, xLim, yLim, ...) used for plotting `f` (or `g` against
`f`, or a 3D curve).  The drawing itself is done in the plotting component.
"""
function plotData(f::ChebTech, g = nothing, h = nothing)
    lens = [length(f)]
    g isa ChebTech && push!(lens, length(g))
    h isa ChebTech && push!(lens, length(h))
    len = maximum(lens)
    npts = min(max(501, Int(mround(4 * pi * len))), techPref(ChebTech).maxLength)
    T = typeof(f)
    data = MStruct(xLine = zeros(0, 0), yLine = zeros(0, 0), xPoints = zeros(0, 0),
                   yPoints = zeros(0, 0), xLim = zeros(0, 0), yLim = zeros(0, 0),
                   defaultXLim = 1, defaultYLim = 1)
    if g === nothing || (g isa AbstractArray && isempty(g))
        data.xLine = chebpts(T, npts)
        data.yLine = get(prolong(f, npts), :values)
        data.xPoints = points(f)
        data.yPoints = coeffs2vals(T, f.coeffs)
        data.yLim = [mminimum(vec(real.(data.yLine))), mmaximum(vec(real.(data.yLine)))]
        data.xLim = [-1.0, 1.0]
    elseif g isa ChebTech
        data.fGrid = MStruct(xLine = chebpts(T, npts), xPoints = chebpts(T, len))
        data.gGrid = MStruct(xLine = chebpts(typeof(g), npts), xPoints = chebpts(typeof(g), len))
        data.xLine = get(prolong(f, npts), :values)
        data.yLine = get(prolong(g, npts), :values)
        data.xPoints = get(prolong(f, len), :values)
        data.yPoints = get(prolong(g, len), :values)
        xdata = [get(f, :lval); data.xLine; get(f, :rval)]
        data.xLim = [mminimum(vec(real.(xdata))), mmaximum(vec(real.(xdata)))]
        ydata = [get(g, :lval); data.yLine; get(g, :rval)]
        data.yLim = [mminimum(vec(real.(ydata))), mmaximum(vec(real.(ydata)))]
        if h isa ChebTech
            data.hGrid = MStruct(xLine = chebpts(typeof(h), npts), xPoints = chebpts(typeof(h), len))
            data.zLine = get(prolong(h, npts), :values)
            data.zPoints = get(prolong(h, len), :values)
        end
    else
        cheb_error("CHEBFUN:CHEBTECH:plotData:dataType", "Invalid data types.")
    end
    return data
end

"""
    plotData(f::TrigTech, g=nothing, h=nothing)

Port of @trigtech/plotData.m: the data used to plot f (or f against g, and
h).  Returns an MStruct with fields xLine, yLine, xPoints, yPoints, yLim,
defaultXLim, defaultYLim (and xLim, fGrid, gGrid, zLine, ... for curves).
"""
function plotData(f::TrigTech, g = nothing, h = nothing)
    len = maximum([length(f), g isa TrigTech ? length(g) : 0, h isa TrigTech ? length(h) : 0])
    npts = min(max(501, Int(mround(4 * pi * len))), techPref(TrigTech).maxLength)
    data = MStruct(xLine = Float64[], yLine = Float64[], xPoints = Float64[], yPoints = Float64[],
                   yLim = Float64[], defaultXLim = 1, defaultYLim = 1)
    if g === nothing || (g isa AbstractArray && isempty(g))
        data.xLine = trigpts(npts)
        tmp = prolong(f, npts)
        data.yLine = tmp.values
        data.xPoints = points(f)
        data.yPoints = f.values
        if isreal(f)
            data.yLine = real.(data.yLine)
            data.yPoints = real.(data.yPoints)
        end
        data.yLim = [mminimum(vec(data.yLine)), mmaximum(vec(data.yLine))]
    elseif g isa TrigTech
        data.fGrid = MStruct(xLine = trigpts(TrigTech, size(f.values, 1)), xPoints = trigpts(TrigTech, len))
        data.gGrid = MStruct(xLine = trigpts(npts), xPoints = trigpts(len))
        data.xLine = get(prolong(f, npts), :values)
        data.yLine = get(prolong(g, npts), :values)
        data.xPoints = get(prolong(f, len), :values)
        data.yPoints = get(prolong(g, len), :values)
        if isreal(f)
            data.xLine = real.(data.xLine)
            data.xPoints = real.(data.xPoints)
        end
        if isreal(g)
            data.yLine = real.(data.yLine)
            data.yPoints = real.(data.yPoints)
        end
        xdata = [rowmat(get(f, :lval)); data.xLine; rowmat(get(f, :rval))]
        data.xLim = [mminimum(vec(xdata)), mmaximum(vec(xdata))]
        ydata = [rowmat(get(g, :lval)); data.yLine; rowmat(get(g, :rval))]
        data.yLim = [mminimum(vec(ydata)), mmaximum(vec(ydata))]
        data.xLine = xdata
        data.yLine = ydata
        if h isa TrigTech
            data.hGrid = MStruct(xLine = trigpts(npts), xPoints = trigpts(len))
            data.zLine = get(prolong(h, npts), :values)
            data.zPoints = get(prolong(h, len), :values)
            if isreal(h)
                data.zLine = real.(data.zLine)
                data.zPoints = real.(data.zPoints)
            end
        end
    else
        cheb_error("CHEBFUN:TRIGTECH:plotData:DataType", "Invalid data types.")
    end
    return data
end
