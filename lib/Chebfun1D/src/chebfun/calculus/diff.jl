# Port of @chebfun/diff.m

"""
    diff(F::ChebFun, n=1, dim=1)

Derivative of a CHEBFUN.

`diff(F)` is the derivative of the column CHEBFUN `F` (for a row CHEBFUN,
the difference across its rows).  At discontinuities, `diff` creates delta
functions (unless `chebfunpref().enableDeltaFunctions` is false).
`diff(F, n)` is the `n`-th derivative; if `n` is not an integer, the
fractional derivative (`fracDiff`) is computed.  `diff(F, n, 2)` is the
`n`-th difference across the columns of an array-valued `F` (or quasimatrix).
"""
function diff(F::AbstractChebfun, n = 1, dim = 1)
    # Trivial case:
    if _calc_isempty(F)
        return F
    end

    if !(n isa Number)
        if n isa AbstractChebfun
            cheb_error("CHEBFUN:CHEBFUN:diff:n", "diff(F,G) no longer implemented.")
        end
        cheb_error("CHEBFUN:CHEBFUN:diff:n", "Second argument must be an integer.")
    end

    if dim isa Number && !any(dim .== [1, 2])
        cheb_error("CHEBFUN:CHEBFUN:diff:dim", "Dimension must either be 1 or 2.")
    end

    if mround(n) != n
        # Fractional derivative:
        return fracDiff(F, n, dim)
    end
    n = Int(n)

    if xor(_calc_first(F).isTransposed, dim == 2)
        # Diff across the finite dimension:
        return _diff_diffFiniteDim(F, n)
    else
        # Diff along the continuous dimension:
        cols = [_diff_diffContinuousDim(f, n) for f in _calc_cols(F)]
        return F isa Quasimatrix ? Quasimatrix(cols) : cols[1]
    end
end

function _diff_diffFiniteDim(f::ChebFun, n)
    f = copy(f)
    f.funs = [diff(g, n, 2) for g in f.funs]
    return f
end
function _diff_diffFiniteDim(F::Quasimatrix, n)
    cols = copy(F.columns)
    numCols = length(cols)
    if numCols <= n
        return ChebFun()
    end
    for j in 1:n
        for k in 1:numCols-j
            cols[k] = cols[k+1] - cols[k]
        end
    end
    cols = cols[1:numCols-n]
    return length(cols) == 1 ? cols[1] : Quasimatrix(cols)
end

function _diff_diffContinuousDim(f::ChebFun, n)
    # Grab some fields from f:
    funs = copy(f.funs)
    numFuns = length(funs)
    numCols = size(f.funs[1], 2)

    # Get the preferences:
    pref = chebfunpref()

    infVals = zeros(0, 0)
    if !pref.enableDeltaFunctions
        # Differentiate each FUN in turn:
        for k in 1:numFuns
            funs[k] = diff(funs[k], n)
        end
    else
        # Delta function tolerance:
        deltaTol = pref.deltaPrefs.deltaTol

        for j in 1:n
            # Detect jumps in the original function and create new deltas.
            deltaMag = _diff_getDeltaMag(funs, numFuns, numCols, deltaTol)
            infVals = Inf .* deltaMag
            for k in 1:numFuns
                funs[k] = diff(funs[k])
                funs[k] = _diff_makeDeltaFun(funs[k], deltaMag[k:k+1, :], deltaTol, pref)
            end
        end
    end

    # Compute new function values at breaks:
    pointValues = chebfun_getValuesAtBreakpoints(funs, f.domain)

    # Reassign data to f:
    I = isinf.(infVals)
    if any(I)
        T = promote_type(eltype(pointValues), eltype(infVals))
        pointValues = Matrix{T}(pointValues)
        pointValues[I] = infVals[I]
    end
    f = copy(f)
    f.funs = funs
    f.pointValues = pointValues
    return f
end

function _diff_getDeltaMag(funs, numFuns, numCols, deltaTol)
    deltaMag = zeros(numFuns + 1, numCols)
    for l in 1:(numFuns-1)
        jmp = rowmat(get(funs[l+1], :lval)) .- rowmat(get(funs[l], :rval))
        if any(abs.(jmp) .> deltaTol)
            if eltype(jmp) <: Complex
                deltaMag = Matrix{ComplexF64}(deltaMag)
            end
            deltaMag[l+1, :] = jmp
        end
    end
    return deltaMag
end

function _diff_makeDeltaFun(f, deltaMag, deltaTol, pref)
    if any(abs.(vec(deltaMag)) .> deltaTol)
        if size(deltaMag, 2) > 1
            cheb_warn("CHEBFUN:CHEBFUN:diff:diffContinuousDim:makeDeltaFun:array",
                      "No support here for array-valuedness at the moment.")
            deltaMag = [0; 0]
        end
        data = MStruct()
        data.domain = f.domain
        data.deltaMag = transpose(deltaMag) ./ 2
        data.deltaLoc = f.domain
        f = plus(deltafun(0, data, pref), f)
    end
    return f
end
