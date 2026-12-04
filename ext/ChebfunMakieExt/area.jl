"""
    area(f::ChebFun)  /  area(f, g)

Return the data `(x, y)` for a filled area plot, with gaps at jumps filled.
Port of @chebfun/area.m. An empty `f` returns `nothing`.
"""
function area(f::AbstractChebfun, varargin...)
    if _calc_isempty(f)
        return nothing
    end
    if _calc_numel(f) > 1
        try
            f = quasi2cheb(f)
        catch
            cheb_error("CHEBFUN:CHEBFUN:area:quasi", "AREA() does not support quasimatrices.")
        end
    end
    if length(varargin) > 0 && varargin[1] isa AbstractChebfun
        g = varargin[1]
        if _calc_numel(g) > 1
            try
                g = quasi2cheb(g)
            catch
                cheb_error("CHEBFUN:CHEBFUN:area:quasi", "AREA() does not support quasimatrices.")
            end
        end
        data = plotData(f, g)
    else
        data = plotData(f)
    end

    x = copy(vec(data.xLine))
    y = copy(_calc_colmat(data.yLine))
    T = eltype(y)
    y = Matrix{T}(y)
    if isnan(x[1])
        x[1] = x[2]
        y[1, :] = y[2, :]
    end
    if isnan(x[end])
        x[end] = x[end-1]
        y[end, :] = y[end-1, :]
    end
    mask = findall(isnan, x)
    for m in mask
        y[m, :] = (y[m+1, :] .+ y[m-1, :]) ./ 2
        x[m] = x[m+1]
    end
    return x, y
end
