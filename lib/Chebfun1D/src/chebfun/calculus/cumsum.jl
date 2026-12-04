# Port of @chebfun/cumsum.m

"""
    cumsum(F::ChebFun, m=1, dim=nothing)

Indefinite integral of a CHEBFUN.

`G = cumsum(F)` is the indefinite integral of the column CHEBFUN `F`, i.e.
`G(x) = integral of F from F.domain[1] to x`.  For a row CHEBFUN this is the
cumulative sum along its columns instead.  `cumsum(F, m)` returns the `m`-th
integral; if `m` is not an integer, the fractional integral (`fracInt`) is
computed.  `cumsum(F, m, 2)` is the cumulative sum over the columns of an
array-valued `F` (`dim = 1`: continuous dimension).

If `F` contains delta functions, they are integrated into jumps.
"""
function cumsum(f::AbstractChebfun, m = 1, dim = nothing)
    # Trivial case:
    if _calc_isempty(f)
        return f
    end
    F1 = _calc_first(f)
    if dim === nothing
        dim = 1 + F1.isTransposed
    end

    if mround(m) != m
        # Fractional integral:
        return fracInt(f, m)
    end
    m = Int(m)

    if (dim == 1 && !F1.isTransposed) || (dim == 2 && F1.isTransposed)
        cols = copy(_calc_cols(f))
        for k in eachindex(cols)
            # (isdelta(f) of @chebfun, inlined: any FUN is a DELTAFUN.)
            if any(g -> isdelta(g), cols[k].funs)
                cols[k] = _cumsum_pruneDeltas(cols[k])
            end
            cols[k] = _cumsum_cumsumContinousDim(cols[k], m)
        end
        return f isa Quasimatrix ? Quasimatrix(cols) : cols[1]
    else
        return _cumsum_cumsumFiniteDim(f, m)
    end
end

function _cumsum_cumsumContinousDim(f::ChebFun, m)
    # Get some basic information from f:
    numFuns = length(f.funs)
    transState = f.isTransposed

    # Check if f is a periodic tech and the mean is not zero. If so then the
    # result is not periodic, so convert to a chebfun with a chebtech.
    # (isPeriodicTech(f) of @chebfun, inlined.)
    if isPeriodicTech(f.funs[1])
        c = trigcoeffs(f)
        numCoeffs = size(c, 1)
        if mod(numCoeffs, 2) == 0
            ind = div(numCoeffs, 2) + 1
        else
            ind = div(numCoeffs + 1, 2)
        end
        if any(abs.(c[ind, :]) .> 1e1 * _calc_vscale(f) * eps())
            f = chebfun(f)
        end
    end

    for l in 1:m
        funs = Fun[]
        rVal = 0
        for j in 1:numFuns
            newFuns = cumsum(f.funs[j])
            if !(newFuns isa AbstractVector)
                newFuns = [newFuns]
            end
            newFuns = Fun[plus(g, rVal) for g in newFuns]
            append!(funs, newFuns)
            rVal = rowmat(get(funs[end], :rval))
            rVal = length(rVal) == 1 ? rVal[1] : rVal
        end
        f = chebfun(funs)
        numFuns = length(f.funs)
    end

    if transState
        f = transpose(f)
    end
    return f
end

function _cumsum_cumsumFiniteDim(f::ChebFun, m)
    f = copy(f)
    # (MATLAB calls the 2-argument FUN/CUMSUM with three arguments here, which
    # errors; the m-fold cumulative sum over the columns is what is meant.)
    funs = copy(f.funs)
    for k in eachindex(funs)
        for j in 1:m
            funs[k] = cumsum(funs[k], 2)
        end
    end
    f.funs = funs
    return f
end
function _cumsum_cumsumFiniteDim(F::Quasimatrix, m)
    cols = copy(F.columns)
    numCols = length(cols)
    for j in 1:m
        for k in 2:numCols-j
            cols[k] = cols[k] + cols[k-1]
        end
    end
    return Quasimatrix(cols)
end

function _cumsum_pruneDeltas(f::ChebFun)
    f = copy(f)
    funs = copy(f.funs)
    nFuns = length(funs)
    for k in 1:(nFuns-1)
        if isdelta(funs[k])
            funs[k], funs[k+1] = transferDeltas(funs[k], funs[k+1])
        end
    end
    f.funs = funs
    return f
end
