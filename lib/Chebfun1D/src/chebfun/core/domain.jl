# Domain manipulation of @chebfun: domain, domainCheck, newDomain, tweakDomain,
# restrict, overlap, merge, join.

"""
    domain(f)                  -> breakpoints of f (a Vector)
    domain(f, "ends")          -> [a, b], the ends of the domain
    a, b = domain(f; nargout = 2)

Port of @chebfun/domain.m.  For a Quasimatrix the union of the domains of the
columns is returned (`domain_merge`).
"""
function domain(f::ChebFun, flag = nothing; nargout::Int = 1)
    if nargout == 2
        dom = f.domain[[1, end]]
        return dom[1], dom[2]
    elseif flag !== nothing
        if _chebfun_streq(flag, "ends")
            return f.domain[[1, end]]
        else
            cheb_error("CHEBFUN:CHEBFUN:domain:unknown", "Unexpected input.")
        end
    end
    return f.domain
end
function domain(F::Quasimatrix, flag = nothing; nargout::Int = 1)
    if nargout == 2 || flag !== nothing
        return domain(F.columns[1], flag; nargout = nargout)
    end
    if length(F.columns) == 1
        return F.columns[1].domain
    end
    return _chebfun_merge_domains([Fk.domain for Fk in F.columns])
end

"""
    pass = domainCheck(f, g)

Port of @chebfun/domainCheck.m: true if the CHEBFUN objects (or domain
vectors) `f` and `g` have the same domain ends (up to `1e-15*hscale`).
"""
domainCheck(f::AbstractChebfun, g) = _chebfun_domainCheck(f, g)
domainCheck(f, g::AbstractChebfun) = _chebfun_domainCheck(f, g)
domainCheck(f::AbstractChebfun, g::AbstractChebfun) = _chebfun_domainCheck(f, g)

function _chebfun_domainCheck(f, g)
    fIsEmpty = _domainCheck_isempty(f)
    gIsEmpty = _domainCheck_isempty(g)

    if fIsEmpty && gIsEmpty           # f, g both empty.
        return true
    elseif xor(fIsEmpty, gIsEmpty)    # Exactly one of f, g is empty.
        return false
    elseif !(g isa Union{ChebFun,Quasimatrix})   # f, g both not empty. f is a CHEBFUN.
        hs = hscale(f)
        gv = Float64.(vec(collect(g)))
        f1 = f isa Quasimatrix ? f.columns[1] : f
        return mnorm(f1.domain[[1, end]] .- gv[[1, end]], Inf) < 1e-15 * hs
    elseif !(f isa Union{ChebFun,Quasimatrix})   # f, g both not empty. g is a CHEBFUN.
        hs = hscale(g)
        fv = Float64.(vec(collect(f)))
        g1 = g isa Quasimatrix ? g.columns[1] : g
        return mnorm(fv[[1, end]] .- g1.domain[[1, end]], Inf) < 1e-15 * hs
    else                              # f, g both not empty CHEBFUN objects.
        hs = max(hscale(f), hscale(g))
        err = domain(f, "ends") .- domain(g, "ends")
        return all((abs.(err) .< 1e-15 * hs) .| isnan.(err))
    end
end
_domainCheck_isempty(f::Union{ChebFun,Quasimatrix}) = isempty(f)
_domainCheck_isempty(f) = _isemptyval(f)

"""
    g = newDomain(f, newDom)

Port of @chebfun/newDomain.m: map the domain of `f` to `newDom` (affinely if
`newDom` has two entries, otherwise breakpoint by breakpoint).
"""
function newDomain(g::ChebFun, newDom)
    newDom = Float64.(vec(collect(newDom)))
    oldDom = g.domain

    if length(newDom) == length(oldDom)
        # Nothing to do here.
    elseif length(newDom) == 2
        # Scale the domain:
        c = oldDom[1]
        d = oldDom[end]
        a = newDom[1]
        b = newDom[2]
        newDom = (b - a) .* (oldDom .- c) ./ (d - c) .+ a
    else
        cheb_error("CHEBFUN:CHEBFUN:newDomain:numints", "Inconsistent domains.")
    end

    # Update the FUN objects:
    g = copy(g)
    funs = copy(g.funs)
    for k in eachindex(funs)
        funs[k] = changeMap(funs[k], newDom[k:k+1])
    end
    g.funs = funs
    # Update the domain:
    g.domain = newDom
    return g
end
newDomain(F::Quasimatrix, newDom) = Quasimatrix([newDomain(f, newDom) for f in F.columns])

"""
    f, g, newBreaksLocF, newBreaksLocG = tweakDomain(f, g, tol, side)

Port of @chebfun/tweakDomain.m: adjust nearby common break points in the
domains of the CHEBFUN objects `f` and `g` (closer than `tol`, default
`2e-15*hscale`) so that they agree.  `side = 0` (default) averages, `side <
0` takes the breakpoints of `f`, `side > 0` those of `g`.  If `g` is a
numeric domain, the breakpoints of `f` are moved to those of `g` (and `g` is
returned tweaked by the breakpoints of `f`, if it has at least 2 entries).
`newBreaksLocF/G` are the indices of the tweaked breakpoints (a vector of
index vectors, one per column, if `g` is numeric).

Always returns a 4-tuple (use `f, g = tweakDomain(f, g)`).
"""
function tweakDomain(f::Union{ChebFun,Quasimatrix}, g = nothing, tol = nothing, side = nothing)
    if _isemptyval(tol)
        tol = nothing
    end

    if isempty(f) || _domainCheck_isempty(g)
        return f, g, Int[], Int[]
    end

    if !(g isa Union{ChebFun,Quasimatrix})
        # Allow a domain to be passed instead of a chebfun.
        gv = Float64.(vec(collect(g isa Number ? [g] : g)))
        dom = munique(gv)
        if f isa ChebFun && isempty(dom)
            return f, g, Int[], Int[]
        end
        if length(dom) >= 2
            domGiven = true
            dom = gv
        else
            domGiven = false
            dom = domain(f isa Quasimatrix ? f.columns[1] : f)  # If not, then use the domain of f.
        end
        if tol === nothing
            hsg = mnorm(dom[[1, end]], Inf)
            if isinf(hsg)
                hsg = 1.0
            end
            tol = 1e-15 * max(hscale(f), hsg)
        end
        cols = f isa Quasimatrix ? copy(f.columns) : ChebFun[f]
        newBreaksLocF = Vector{Vector{Int}}(undef, length(cols))
        for k in eachindex(cols)                # Loop over columns of f.
            cols[k], dom, newBreaksLocF[k], _ = _tweakDomain_pair(cols[k], dom, tol, 1)
        end
        f = f isa Quasimatrix ? Quasimatrix(cols) : cols[1]
        if domGiven
            g = dom
        end
        return f, g, newBreaksLocF, Int[]
    end

    if f isa Quasimatrix || g isa Quasimatrix
        cheb_error("CHEBFUN:CHEBFUN:tweakDomain:quasi",
                   "tweakDomain does not support multiple quasimatrix inputs.")
    end

    # Determine a tolerance:
    if tol === nothing
        hs = max(hscale(f), hscale(g))
        tol = 2e-15 * hs
    end
    if side === nothing || _isemptyval(side)
        side = 0
    end

    return _tweakDomain_pair(f, g, tol, side)
end

# The main part of tweakDomain for a CHEBFUN f and a CHEBFUN or a domain
# vector g (the MATLAB `dummy` struct).
function _tweakDomain_pair(f::ChebFun, g, tol, side)
    fdomain = copy(f.domain)
    gdomain = g isa ChebFun ? copy(g.domain) : Float64.(vec(collect(g)))

    fDom = copy(fdomain)
    gDom = copy(gdomain)
    # Ignore tiny intervals:
    tinyIntsF = Base.diff(fDom) .< 2 * tol
    fDom[[tinyIntsF; false] .| [false; tinyIntsF]] .= NaN  # Set to NaN to fool abs(a-b) in
    tinyIntsG = Base.diff(gDom) .< 2 * tol                # diffDomains below. This prevents
    gDom[[tinyIntsG; false] .| [false; tinyIntsG]] .= NaN  # these points from being included.

    # Find nearby breakpoints:
    diffDomains = abs.(reshape(fDom, 1, :) .- gDom)
    idx = (diffDomains .> 0) .& (diffDomains .< tol)
    newBreaksLocF = vec(any(idx, dims = 1))
    newBreaksLocG = vec(any(idx, dims = 2))

    if side == 0      # Average
        newBreaks = (fdomain[newBreaksLocF] .+ gdomain[newBreaksLocG]) ./ 2
    elseif side < 0   # Take f
        newBreaks = fdomain[newBreaksLocF]
    else              # Take g
        newBreaks = gdomain[newBreaksLocG]
    end

    # If there's an integer nearby, use that:
    rndIdx = abs.(mround.(newBreaks) .- newBreaks) .< tol
    newBreaks[rndIdx] = mround.(newBreaks[rndIdx])

    # Update the domains:
    fdomain[newBreaksLocF] = newBreaks
    gdomain[newBreaksLocG] = newBreaks
    newBreaksLocF = findall(newBreaksLocF)
    newBreaksLocG = findall(newBreaksLocG)

    # Update the funs:
    f = _tweakDomain_updateFuns(f, fdomain, newBreaksLocF)
    if g isa ChebFun
        g = _tweakDomain_updateFuns(g, gdomain, newBreaksLocG)
    else
        g = gdomain
    end

    return f, g, newBreaksLocF, newBreaksLocG
end

function _tweakDomain_updateFuns(f::ChebFun, newdom, locs)
    f = copy(f)
    f.domain = newdom
    isempty(locs) && return f
    funs = copy(f.funs)
    for k in locs
        if k == 1                         # First break point is special.
            funs[k] = changeMap(funs[k], newdom[[k, k+1]])
        elseif k == length(funs) + 1      # As is the last.
            funs[k-1] = changeMap(funs[k-1], newdom[[k-1, k]])
        else
            funs[k-1] = changeMap(funs[k-1], newdom[[k-1, k]])
            funs[k] = changeMap(funs[k], newdom[[k, k+1]])
        end
    end
    f.funs = funs
    return f
end

"""
    g = restrict(f, newDomain)

Port of @chebfun/restrict.m: restrict the CHEBFUN `f` to the subinterval
`[newDomain[1], newDomain[end]]`, introducing breakpoints at the interior
entries of `newDomain`.
"""
function restrict(F::Union{ChebFun,Quasimatrix}, newDomain)
    # Tweak the new domain so that it agrees with the domain of F:
    F, newDomain, _, _ = tweakDomain(F, newDomain)
    newDomain = Float64.(vec(collect(newDomain isa Number ? [newDomain] : newDomain)))

    if F isa Quasimatrix
        return Quasimatrix([_restrict_columnRestrict(Fk, newDomain) for Fk in F.columns])
    end
    return _restrict_columnRestrict(F, newDomain)
end

function _restrict_columnRestrict(f::ChebFun, newDomain)
    # Remove duplicate entries:
    newDomain = newDomain[[true; Base.diff(newDomain) .!= 0]]

    # Check if the new domain is valid:
    if isempty(f)
        return f
    elseif isempty(newDomain) || length(newDomain) == 1
        return ChebFun()
    end

    # Restrict is not well-defined for periodic chebfuns.
    if isPeriodicTech(f)
        f = chebfun(f)
    end

    oldDomain = copy(f.domain)
    if length(newDomain) == 2 && domainCheck(f, newDomain[[1, end]])
        # Nothing to do here!
        return f
    end

    if newDomain[1] < oldDomain[1] || newDomain[end] > oldDomain[end] ||
       any(Base.diff(newDomain) .< 0)
        cheb_error("CHEBFUN:CHEBFUN:restrict:subdom", "Not a valid subdomain.")
    end

    # Obtain FUNs and pointValues from f:
    funs = copy(f.funs)
    pointValues = f.pointValues

    # Discard unnecessary intervals.  Note that we are careful to preserve
    # the breakpoints and pointValues of the intervals that remain.
    discardIntsLeft = oldDomain[2:end] .< newDomain[1]
    keep = .![discardIntsLeft; false]
    oldDomain = oldDomain[keep]
    funs = funs[.!discardIntsLeft]
    pointValues = pointValues[keep, :]
    discardIntsRight = oldDomain[1:end-1] .> newDomain[end]
    keep = .![false; discardIntsRight]
    oldDomain = oldDomain[keep]
    funs = funs[.!discardIntsRight]
    pointValues = pointValues[keep, :]

    # Take the union of the old and new breakpoints:
    if !isempty(oldDomain[2:end-1])  # Required due to Matlab union() behavior.
        newDomain = munique([oldDomain[2:end-1]; newDomain])
    end

    # Loop over each FUN in f and restrict:
    numFuns = length(funs)
    newFuns = Vector{Fun}(undef, length(newDomain) - 1)
    l = 0
    for k in 1:numFuns
        # Find the indices of newDomain that lie within the domain of the kth
        # FUN:
        subsIdx = (newDomain .>= oldDomain[k]) .& (newDomain .<= oldDomain[k+1])
        if sum(subsIdx) == 2
            # restrict() will return a FUN, so we use {}:
            newFuns[l+1] = restrict(funs[k], newDomain[subsIdx])
            l = l + 1
        else
            # restrict() will return a cell, so we use ():
            numSubs = sum(subsIdx) - 1
            if numSubs > 0
                newFuns[l.+(1:numSubs)] = restrict(funs[k], newDomain[subsIdx])
                l = l + numSubs
            end
        end
    end

    # Get the new pointValues:
    newPointValues = chebfun_getValuesAtBreakpoints(newFuns)
    # Use the old pointValues at the old breakpoints:
    mask = [x in newDomain for x in oldDomain]
    locB = [something(findfirst(==(x), newDomain), 0) for x in oldDomain]
    locB = locB[locB .!= 0]
    T = promote_type(eltype(newPointValues), eltype(pointValues))
    newPointValues = Matrix{T}(newPointValues)
    newPointValues[locB, :] = pointValues[mask, :]

    # Assign data to CHEBFUN:
    f = copy(f)
    f.domain = newDomain
    f.funs = newFuns
    f.pointValues = newPointValues
    return f
end

"""
    f, g = overlap(f, g)

Port of @chebfun/overlap.m: give the CHEBFUN objects `f` and `g` the same
breakpoints (the union of the two sets of breakpoints).  The domains of `f`
and `g` must agree.
"""
function overlap(f::Union{ChebFun,Quasimatrix}, g::Union{ChebFun,Quasimatrix})
    # Check the domains:
    if !domainCheck(f, g)
        cheb_error("CHEBFUN:CHEBFUN:overlap:domains",
                   "Inconsistent domains; domain(f) ~= domain(g).")
    end

    # Get the domains:
    fDom = domain(f)::Vector{Float64}
    gDom = domain(g)::Vector{Float64}

    if f isa ChebFun && g isa ChebFun
        if length(fDom) == length(gDom) && all(fDom .== gDom)
            # Domains already match! Nothing to do here.
            return f, g
        end
        # Tweak domain to allow for some tolerance:
        f, g, _, _ = tweakDomain(f, g)
        fDom = domain(f)::Vector{Float64}
        gDom = domain(g)::Vector{Float64}
    else
        g, _, _, _ = tweakDomain(g, fDom)
        gDom = domain(g)::Vector{Float64}
        f, _, _, _ = tweakDomain(f, gDom)
        fDom = domain(f)::Vector{Float64}
    end

    # Take the union of the domains:
    newDom = munique([fDom; gDom])

    # Restrict f and g to the new domain:
    f = restrict(f, newDom)
    g = restrict(g, newDom)
    return f, g
end

"""
    f = merge(f, index, pref)
    f, mergedPts = merge(f, index, pref; nargout = 2)

Port of @chebfun/merge.m: remove unnecessary breakpoints from the CHEBFUN
`f`.  `index` (default: all interior breakpoints, also `"all"`) are the
indices of the breakpoints to attempt to remove; `pref` a ChebfunPref.  A
breakpoint is removed if the resulting merged FUN is happy with fewer than
`maxLength` points (`splitLength` if splitting is on) and the jump at the
breakpoint is small.  `mergedPts` are the indices of the removed breaks.
"""
function Base.merge(f::ChebFun, index = nothing, pref = nothing; nargout::Int = 1)
    # Deal with input arguments:
    isTrans = f.isTransposed
    if isTrans
        f = copy(f)
        f.isTransposed = false
    end

    if index === nothing && pref === nothing
        # Choose all the breakpoints:
        index = collect(2:length(f.funs))
        pref = chebfunpref()
    elseif pref === nothing
        if index isa MStruct || index isa ChebfunPref   # MERGE(F, PREF)
            pref = chebfunpref(index)
            index = collect(2:length(f.funs))
        else                                            # MERGE(F, INDEX)
            pref = chebfunpref()
        end
    end

    f, mergedPts = _merge_mergeColumn(f, index, chebfunpref(pref))

    if isTrans
        f = copy(f)
        f.isTransposed = true
    end

    return nargout > 1 ? (f, mergedPts) : f
end
Base.merge(F::Quasimatrix, args...; kw...) =
    cheb_error("CHEBFUN:CHEBFUN:merge:quasi", "MERGE does not support quasimatrices.")

function _merge_mergeColumn(f, index, pref)
    if index === nothing || (index isa AbstractArray && isempty(index))
        # No breaks to be merged!
        return f, Int[]
    elseif index isa AbstractString || index isa Symbol
        # 'all' was passed.
        index = collect(2:length(f.funs))
    else
        # Remove indices corresponding to end points.
        index = munique(Int.(vec(collect(index isa Number ? [index] : index))))
        index = index[.!((index .<= 1) .| (index .> length(f.funs)))]
        if isempty(index)
            # No breaks to be merged!
            return f, Int[]
        end
    end

    # Obtain scales of the CHEBFUN:
    if !mtrue(pref.splitting)
        maxn = pref.techPrefs.maxLength
    else
        maxn = pref.splitPrefs.splitLength
    end
    pref.techPrefs.maxLength = maxn
    if mtrue(pref.splitting)
        pref.techPrefs.extrapolate = true
    end
    vs = vscale(f)
    hs = hscale(f)
    pref.chebfuneps = max(eps(), pref.chebfuneps)

    # Store information about the CHEBFUN:
    mergedPts = Int[]
    oldPointVals = f.pointValues
    oldDom = f.domain
    oldFuns = f.funs
    newPointVals = copy(oldPointVals)
    newDom = copy(oldDom)
    newFuns = copy(oldFuns)

    vsr = rowmat(vs)
    for k in index
        # Find corresponding break:
        j = findfirst(==(oldDom[k]), newDom)

        # Prevent merge if the result will be too long:
        lengthPrevFun = length(newFuns[j-1])
        lengthThisFun = length(newFuns[j])
        if lengthPrevFun + lengthThisFun >= 1.2 * maxn
            continue
        end

        # Prevent merging if there are jumps:
        v = [oldPointVals[k:k, :]; rowmat(rval(oldFuns[k-1])); rowmat(lval(oldFuns[k]))]
        jumps = mnorm(v[[1, 1], :] .- v[2:3, :], Inf) ./ vsr
        if all(jumps .>= 1e3 * pref.chebfuneps) || any(isinf, v)
            continue
        end

        # Attempt to merge:
        mergedFun, ishappy = merge(newFuns[j-1], newFuns[j], vs, hs, pref; nargout = 2)

        # Prevent merge if the result is not happy:
        if !ishappy
            continue
        end

        # Merge successful!
        push!(mergedPts, k)                     # Store index of the removed point.
        newFuns[j-1] = mergedFun                # Insert new fun.
        deleteat!(newFuns, j)                   # Remove unneeded fun.
        newDom = [newDom[1:j-1]; newDom[j+1:end]]   # Update domain.
        newPointVals = [newPointVals[1:j-1, :]; newPointVals[j+1:end, :]]
    end

    # Assign data to CHEBFUN:
    f = copy(f)
    f.domain = newDom
    f.funs = newFuns
    f.pointValues = newPointVals
    return f, mergedPts
end

"""
    f = join(f1, f2, ...)

(`join()` with no arguments, an empty CHEBFUN in MATLAB, is `ChebFun()`.)

Port of @chebfun/join.m: concatenate the CHEBFUN objects `f1, f2, ...` so that
the domain of `f2` follows that of `f1`, etc. (the domains are translated).
"""
function Base.join(f1::Union{ChebFun,Quasimatrix}, fs::Union{ChebFun,Quasimatrix}...)
    varargin = (f1, fs...)
    nargin = length(varargin)
    if nargin == 1
        return varargin[1]
    end

    numCols = [numColumns(v) for v in varargin]
    numEls = [v isa Quasimatrix ? length(v.columns) : 1 for v in varargin]
    if any(numCols .> 1)
        # Array-valued CHEBFUN or quasimatrix: join column by column.
        args = [cheb2cell(v) for v in varargin]
        ncol = length(args[1])
        if any(a -> length(a) != ncol, args)
            cheb_error("CHEBFUN:CHEBFUN:join:dim", "Matrix dimensions must agree.")
        end
        cols = ChebFun[_join_columnJoin([args[j][k] for j in 1:nargin]...) for k in 1:ncol]
        f = Quasimatrix(cols)
        if all(numEls .== 1)
            f = quasi2cheb(f)
        end
        return f
    end
    return _join_columnJoin(varargin...)
end

function _join_columnJoin(varargin...)
    # Check transpose state:
    transStates = [v.isTransposed for v in varargin]
    if !(all(transStates) || all(.!transStates))
        cheb_error("CHEBFUN:CHEBFUN:join:columnJoin:trans",
                   "All inputs to JOIN must have the same transposition state.")
    end
    transState = transStates[1]

    # Extract the FUNs:
    funs = Fun[fk for v in varargin for fk in v.funs]

    # Compute the new domains:
    oldDom = reduce(vcat, [rowmat(Float64.(collect(get(fk, :domain)))) for fk in funs])
    lengths = oldDom[:, 2] .- oldDom[:, 1]
    newDom = copy(oldDom)
    for k in 2:length(funs)
        newDom[k, :] = newDom[k-1, 2] .+ [0, lengths[k]]
        funs[k] = changeMap(funs[k], newDom[k, :])
    end

    # Make the new CHEBFUN:
    f = chebfun(funs)
    f.isTransposed = transState
    return f
end
