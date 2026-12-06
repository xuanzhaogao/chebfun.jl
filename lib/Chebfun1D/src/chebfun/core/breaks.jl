import ChebfunCore: _chebtech_legacy_samples

# Breakpoint utilities of @chebfun: getValuesAtBreakpoints,
# thresholdBreakpointValues, resetPointValues, tolUnion, tolUnique,
# whichInterval, addBreaks, addBreaksAtRoots, getRootsForBreaks.

"""
    breakpoints(f)
    breakpoints(f, j)

Return a copy of the physical breakpoints. For a quasimatrix, give the column
`j` to select its breakpoints, or omit it to get a vector of breakpoint lists.
"""
breakpoints(f::ChebFun) = copy(f.domain)
function breakpoints(f::ChebFun, j::Integer)
    checkbounds(f.pointValues, :, j)
    return breakpoints(f)
end
breakpoints(q::Quasimatrix) = [breakpoints(f) for f in q.columns]
breakpoints(q::Quasimatrix, j::Integer) = breakpoints(q.columns[j])

"""
    pointvalues(f)
    pointvalues(f, j)

Return a copy of the stored values at the physical breakpoints, one row per
breakpoint. With `j`, return a one-column matrix. For a quasimatrix, omitting
`j` returns a vector of matrices on the independent column partitions.
"""
pointvalues(f::ChebFun) = copy(f.pointValues)
pointvalues(f::ChebFun, j::Integer) = f.pointValues[:, j:j]
pointvalues(q::Quasimatrix) = NumMat[pointvalues(f) for f in q.columns]
pointvalues(q::Quasimatrix, j::Integer) = pointvalues(q.columns[j])

# Borrow the coefficient buffer of the local smooth series.
_chebfun_piece_coeffview(f::ChebFun, k::Integer) = get(f.funs[k], :coeffs)::NumMat

"""
    coefficients(f, k)
    coefficients(f, k, j)

Return a copy of the stored coefficients of piece `k` in its local basis.
For a singular or delta piece, these are the coefficients of its smooth
part. With `j`, return a one-column matrix. A quasimatrix requires `j` to
identify the column whose partition contains piece `k`.
"""
coefficients(f::ChebFun, k::Integer) = copy(_chebfun_piece_coeffview(f, k))
coefficients(f::ChebFun, k::Integer, j::Integer) = _chebfun_piece_coeffview(f, k)[:, j:j]
coefficients(q::Quasimatrix, k::Integer, j::Integer) = coefficients(q.columns[j], k)

"""
    ncoefficients(f, k[, j])

Return the number of coefficient rows in piece `k`. For a quasimatrix,
supply the partition's column index `j`.
"""
ncoefficients(f::ChebFun, k::Integer) = size(_chebfun_piece_coeffview(f, k), 1)
function ncoefficients(f::ChebFun, k::Integer, j::Integer)
    c = _chebfun_piece_coeffview(f, k)
    checkbounds(c, :, j)
    return size(c, 1)
end
ncoefficients(q::Quasimatrix, k::Integer, j::Integer) = ncoefficients(q.columns[j], k)

"""
    vals = chebfun_getValuesAtBreakpoints(funs, ends, op)

Port of the static method `chebfun.getValuesAtBreakpoints`: determine the
values of a CHEBFUN at its breakpoints.  Returns a (K+1) x m matrix of values
of the funs at the breakpoints `ends`.  If `op` is a function (not numeric
data or a cell), the values are `op(ends)`; NaN values (and evaluations that
throw a `DomainError`, MATLAB returns NaN there) are replaced by the average of
the left and right limits of the funs.  Otherwise the left/right limits are
averaged.
"""
Base.@nospecializeinfer function chebfun_getValuesAtBreakpoints(funs, ends = nothing, @nospecialize(op = nothing);
                                                         detect_complex=false, strict_shape=false, storage_type=nothing)
    numFuns = length(funs)

    if numFuns == 1 && isempty(funs[1])
        return zeros(0, 0)
    end

    numCols = size(funs[1], 2)
    if strict_shape && any(f -> size(f, 2) != numCols, funs)
        throw(DimensionMismatch("the callback changed component width across pieces"))
    end

    if op === nothing || isnumeric_op(op) || op isa ValsCoeffs || _chebfun_iscell(op)
        # Take the average of the left and right values:
        lvals = [rowmat(lval(fk)) for fk in funs]
        rvals = [rowmat(rval(fk)) for fk in funs]
        T = promote_type(Float64, map(eltype, lvals)..., map(eltype, rvals)...)
        vals = zeros(T, numFuns + 1, numCols)
        vals[1, :] = lvals[1]
        for k in 2:numFuns
            vals[k, :] = (rvals[k-1] .+ lvals[k]) ./ 2
        end
        vals[numFuns+1, :] = rvals[numFuns]
        return vals
    end

    # Evaluate OP at the breakpoints:
    x = collect(Float64, ends)
    v = _chebfun_safeevalop(op, x, detect_complex, storage_type)
    if strict_shape && size(v) != (numFuns + 1, numCols)
        throw(DimensionMismatch("the callback changed shape at the breakpoints"))
    end
    T = promote_type(Float64, eltype(v))
    vals = zeros(T, numFuns + 1, numCols)
    vals[1:numFuns+1, :] = size(v, 2) == numCols ? v : repeat(v[:, 1:1], 1, numCols)

    # Replace NaN values with left and right values:
    mask = isnan.(vals[1:numFuns+1, :])
    if any(mask[1, :])
        lvals = rowmat(lval(funs[1]))
        vals = _gvab_setmasked(vals, 1, mask[1, :], lvals)
    end

    for k in 2:numFuns
        if any(mask[k, :])
            lrvals = (rowmat(rval(funs[k-1])) .+ rowmat(lval(funs[k]))) ./ 2
            vals = _gvab_setmasked(vals, k, mask[k, :], lrvals)
        end
    end

    if any(mask[numFuns+1, :])
        rvals = rowmat(rval(funs[numFuns]))
        vals = _gvab_setmasked(vals, numFuns + 1, mask[numFuns+1, :], rvals)
    end

    return vals
end

function _gvab_setmasked(vals, row, m, newrow)
    T = promote_type(eltype(vals), eltype(newrow))
    vals = Matrix{T}(vals)
    vals[row, m] = newrow[1, m]
    return vals
end

# Evaluate an op at points; points where a (pointwise) Julia function throws a
# DomainError (e.g. sin(Inf)) give NaN, as in MATLAB.
Base.@nospecializeinfer function _chebfun_safeevalop(@nospecialize(op), x::AbstractVector,
                                                    detect_complex=false, storage_type=nothing)
    try
        return _chebtech_legacy_samples(op, x, detect_complex, storage_type)
    catch err
        (err isa DomainError || err isa InexactError) || rethrow()
        op isa VecOp && rethrow()
        vals = Any[]
        for xk in x
            vk = try
                _chebtech_legacy_samples(op, [xk], detect_complex, storage_type)
            catch err2
                (err2 isa DomainError || err2 isa InexactError) || rethrow()
                fill(NaN, 1, 1)
            end
            push!(vals, vk)
        end
        m = maximum(size(v, 2) for v in vals)
        vals = [size(v, 2) == m ? v : fill(v[1], 1, m) for v in vals]
        out = reduce(vcat, vals)
        return detect_complex && eltype(out) <: Complex ? Matrix{ComplexF64}(out) : floatmat(out)
    end
end

"""
    f = thresholdBreakpointValues(f)

Port of @chebfun/thresholdBreakpointValues.m (private): set breakpoint
values whose magnitude is less than `10*vscale(f)*eps` to zero.
"""
function thresholdBreakpointValues(f::ChebFun)
    f = copy(f)
    breakVals = copy(f.pointValues)
    breakVals[abs.(breakVals) .< 10 * mmaximum(vec(collect(vscale(f)))) * eps()] .= 0
    f.pointValues = breakVals
    return f
end
thresholdBreakpointValues(F::Quasimatrix) =
    Quasimatrix([thresholdBreakpointValues(f) for f in F.columns])

"""
    f = resetPointValues(f)

Port of @chebfun/resetPointValues.m: reset the pointValues of `f` to the
average of the left and right limits at each breakpoint.
"""
function resetPointValues(f::ChebFun)
    f = copy(f)
    f.pointValues = chebfun_getValuesAtBreakpoints(f.funs)
    return f
end
resetPointValues(F::Quasimatrix) = Quasimatrix([resetPointValues(f) for f in F.columns])

"""
    C = chebfun_tolUnion(A, B, tol)

Port of the static method `chebfun.tolUnion`: like `union` but merges values
of `A` and `B` closer than `tol` (default `100*eps*max(norm(A,Inf),
norm(B,Inf))`) into their average.
"""
function chebfun_tolUnion(A, B, tol = nothing)
    A = Float64.(vec(collect(A)))
    B = Float64.(vec(collect(B)))
    if tol === nothing
        tol = 100 * eps() * max(mnorm(A, Inf), mnorm(B, Inf))
    end
    C = munique([A; B])
    ind = findall(Base.diff(C) .< tol)
    C[ind] = (C[ind] .+ C[ind.+1]) ./ 2
    deleteat!(C, ind .+ 1)
    return C
end

"""
    C = chebfun_tolUnique(A, tol)

Port of the static method `chebfun.tolUnique`: like `unique` but merges values
closer than `tol` (default `100*eps*norm(A,Inf)`) into their average.
"""
function chebfun_tolUnique(A, tol = nothing)
    A = Float64.(vec(collect(A)))
    # (MATLAB's `nargin < 3` test means the default is always used.)
    tol = 100 * eps() * mnorm(A, Inf)
    C = munique(A)
    ind = findall(Base.diff(C) .< tol)
    C[ind] = (C[ind] .+ C[ind.+1]) ./ 2
    deleteat!(C, ind .+ 1)
    return C
end

"""
    indx = chebfun_whichInterval(dom, x, direction)

Port of the static method `chebfun.whichInterval`: the index of the interval
of the domain `dom` containing each point of `x` (an array of the same size
as `x`; `-Inf` left of the domain, `Inf` right of it).  A point at a
breakpoint belongs to the interval on its left unless `direction > 0`.
"""
function chebfun_whichInterval(dom, x, direction = nothing)
    dom = Float64.(vec(collect(dom)))
    numInts = length(dom) - 1
    xReal = real.(x isa Number ? [x] : x)
    indx = fill(NaN, size(xReal))

    # Points to the left of the domain:
    indx[xReal .< dom[1]] .= -Inf

    if direction !== nothing && direction > 0
        mygt = (x, y) -> x >= y
        mylt = (x, y) -> x < y
    else
        mygt = (x, y) -> x > y
        mylt = (x, y) -> x <= y
    end

    # Points within the domain:
    indx[xReal .== dom[1]] .= 1
    for j in 1:numInts
        indx[mygt.(xReal, dom[j]) .& mylt.(xReal, dom[j+1])] .= j
    end
    indx[xReal .== dom[end]] .= numInts

    # Points to the right of the domain:
    indx[xReal .> dom[end]] .= Inf

    return x isa Number ? indx[1] : indx
end

"""
    f = addBreaks(f, breaks, tol)

Port of @chebfun/addBreaks.m: add breakpoints `breaks` to the domain of `f`,
ignoring those within `max(100*eps*max(min(diff(dom)), 1), tol)` of existing
breakpoints (`tol` defaults to 0).
"""
function addBreaks(f::ChebFun, breaks, tol = 0)
    # Ensure breaks is a column vector, sorted and unique:
    breaks = munique(Float64.(vec(collect(breaks))))

    # Discard breaks at infinity:
    breaks = breaks[.!isinf.(breaks)]

    # Discard breaks too close to an existing breakpoint:
    domain = f.domain[isfinite.(f.domain)]
    breakTol = isempty(domain) || length(domain) < 2 ?
               Float64[] : max(100 * eps() * max(minimum(Base.diff(domain)), 1), tol)
    dist = abs.(breaks .- reshape(domain, 1, :))
    if !isempty(dist) && !isempty(breakTol)
        breaks = breaks[.!vec(any(dist .< breakTol, dims = 2))]
    end

    # Add the breaks:
    if !isempty(breaks)
        dom = munique([f.domain; breaks])
        # Note that restrict() is not well-defined for periodic chebfuns.
        if isPeriodicTech(f)
            f = chebfun(f)
        end
        f = restrict(f, dom)
    end
    return f
end

"""
    f = addBreaksAtRoots(f, tol)

Port of @chebfun/addBreaksAtRoots.m: add breaks at appropriate roots of `f`
(`tol` defaults to 0; a ChebfunPref gives `tol = pref.techPrefs.chebfuneps`).
"""
function addBreaksAtRoots(f::ChebFun, tol = 0)
    if tol isa ChebfunPref
        tol = tol.techPrefs.chebfuneps
    end
    return _addBreaksAtRoots_column(f, tol)
end
function addBreaksAtRoots(F::Quasimatrix, tol = 0)
    if tol isa ChebfunPref
        tol = tol.techPrefs.chebfuneps
    end
    return Quasimatrix([_addBreaksAtRoots_column(f, tol) for f in F.columns])
end

function _addBreaksAtRoots_column(f::ChebFun, tol)
    # Get the roots of the CHEBFUN and polish for use as breakpoints.
    rBreaks, rAll = getRootsForBreaks(f, tol; nargout = 2)

    # Add the new breaks:
    if !isempty(rBreaks)
        oldDomain = f.domain
        f = addBreaks(f, rBreaks, tol)

        # Enforce zero pointValues at the roots: (Only if something has
        # changed in the domain)
        if !isequal(f.domain, oldDomain)
            f = copy(f)
            pv = copy(f.pointValues)
            rAllm = rAll isa AbstractMatrix ? rAll : reshape(rAll, :, 1)
            for k in 1:numColumns(f)
                pv[[x in view(rAllm, :, k) for x in f.domain], k] .= 0
            end
            f.pointValues = pv
        end
    end
    return f
end

"""
    rBreaks = getRootsForBreaks(f, tol)
    rBreaks, rAll = getRootsForBreaks(f, tol; nargout = 2)

Port of @chebfun/getRootsForBreaks.m: the roots of `f` (sorted, without NaNs
and duplicates closer than `max(eps*hscale(f), tol)`) for use as breakpoints.
`rAll` are all the roots, as returned by `roots(f, "nozerofun", "nojump",
"nobreaks")`.
"""
function getRootsForBreaks(f, tol = 0; nargout::Int = 1)
    # Locate roots:
    rAll = roots(f, "nozerofun", "nojump", "nobreaks")

    # Since each column of an array-valued CHEBFUN must have the same
    # breakpoints, we simply take unique(r(:)) and remove any remaining NaNs.
    rBreaks = sort(vec(collect(rAll)))
    rBreaks = rBreaks[.!isnan.(rBreaks)]

    # Discard any roots which are closer than the accuracy of the CHEBFUN:
    rootTol = max(eps() * hscale(f), tol)
    if !isempty(rBreaks)
        keep = [true; Base.diff(rBreaks) .>= rootTol]
        rBreaks = rBreaks[keep]
    end

    return nargout > 1 ? (rBreaks, rAll) : rBreaks
end
