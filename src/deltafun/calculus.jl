# Port of @deltafun calculus, evaluation and restriction:
#   feval.m, sum.m, cumsum.m, diff.m, innerProduct.m, conv.m, restrict.m,
#   roots.m, minandmax.m, max.m, min.m, changeMap.m, flipud.m, simplify.m

# Wrap a fun or a cell array (Vector) of funs into a Vector{Fun}.
_df_funcell(h::AbstractVector) = Fun[x for x in h]
_df_funcell(h::Tuple) = Fun[x for x in h]
_df_funcell(h::Fun) = Fun[h]

# --------------------------------------------------------------------- feval --
"""
    feval(f::DeltaFun, x)
    feval(f::DeltaFun, x, "left"/"right")

Port of @deltafun/feval.m.  At a nontrivial delta function a signed infinity
is returned; where there are only derivatives of delta functions, NaN.  With
a third argument (left/right limits) the delta functions are ignored and the
funPart is evaluated.
"""
function feval(f::DeltaFun, x, varargin...)
    # Trivial cases:
    if isempty(f)
        return Float64[]
    elseif x isa AbstractArray && isempty(x)
        # Return empty matrix with dimensions of the appropriate size.
        return zeros(size(x))
    end

    # LEFT AND RIGHT LIMITS: feval(f, x, 'left') and feval(f, x, 'right').
    # Since delta functions are localised, in these limit cases, neglect
    # delta functions and call the feval() of the funPart (bndfun/unbndfun
    # feval ignores the extra argument):
    if !isempty(varargin)
        return feval(f.funPart, x)
    end

    # Evaluate the smooth part.
    val = feval(f.funPart, x)

    pref = chebfunpref()
    proximityTol = pref.deltaPrefs.proximityTol

    # Make sure there are no trivial delta functions:
    f = simplifyDeltas(f)
    if f isa DeltaFun
        val = val isa AbstractArray ? copy(val) : val
        deltaLoc = f.deltaLoc
        for i in eachindex(deltaLoc)
            if deltaLoc[i] == 0
                # Avoid divide by zero:
                idx = abs.(x .- deltaLoc[i]) .< proximityTol
            else
                # Check the relative distance from delta function locations:
                idx = abs.((x .- deltaLoc[i]) ./ deltaLoc[i]) .< proximityTol
            end

            if abs(f.deltaMag[1, i]) > 0
                # If there is a delta function, assign a signed infinity:
                val = _df_setvals(val, idx, Inf * sign(f.deltaMag[1, i]))
            else
                # If there is no delta function but higher order, assign NaNs:
                val = _df_setvals(val, idx, NaN)
            end
        end
    end
    return val
end

# MATLAB `val(idx) = v` (logical idx of the same size/numel as val).
_df_setvals(val::Number, idx, v) = mtrue(idx) ? v : val
function _df_setvals(val::AbstractArray, idx, v)
    any(idx) || return val
    T = promote_type(eltype(val), typeof(v))
    val = T === eltype(val) ? val : Array{T}(val)
    val[vec(collect(idx))] .= v
    return val
end

# ----------------------------------------------------------------------- sum --
"""
    sum(f::DeltaFun)

Port of @deltafun/sum.m: integral of the funPart plus the sum of the
magnitudes of the (zeroth order) delta functions.  (Derivatives of delta
functions integrate to zero.)
"""
function sum(f::DeltaFun)
    # sum([]) = 0 in MATLAB:
    out = f.funPart === nothing ? 0.0 : sum(f.funPart)

    # Add integral of delta functions:
    if !isempty(f.deltaMag)
        out = out .+ sum(f.deltaMag[1, :])
    end
    return out
end

# -------------------------------------------------------------------- cumsum --
"""
    g = cumsum(f::DeltaFun)

Port of @deltafun/cumsum.m: indefinite integral of a DeltaFun.  Derivatives
of delta functions are integrated by shifting the rows of `deltaMag` upward;
delta functions become jumps, in which case a `Vector{Fun}` of pieces (MATLAB
cell array) is returned.  Otherwise a ClassicFun or DeltaFun is returned.
(The arguments `k` and `dim` are ignored, as in MATLAB.)
"""
function cumsum(f::DeltaFun, k = nothing, dim = nothing)
    # Trivial case:
    if isempty(f)
        # Return an empty deltafun in this case:
        return DeltaFun()
    end

    deltaMag = f.deltaMag
    deltaLoc = f.deltaLoc

    # Get tolerance:
    pref = chebfunpref()
    deltaTol = pref.deltaPrefs.deltaTol

    if !anyDelta(f)
        return cumsum(f.funPart)
    end

    # Clean up delta functions:
    f = simplifyDeltas(f)

    # Determine locations where jumps are to be introduced:
    idx = vec(abs.(deltaMag[1, :]) .>= deltaTol)
    jumpLocs = deltaLoc[idx]

    # Determine the value of jumps;
    jumpVals = deltaMag[1, idx]

    # Remove the first row of deltaMag matrix since it is being integrated:
    if size(deltaMag, 1) > 1
        deltaMag = deltaMag[2:end, :]
        deltaMag, deltaLoc = deltafun_cleanColumns(deltaMag, deltaLoc)
    else
        deltaMag = zeros(0, 0)
        deltaLoc = Float64[]
    end

    if isempty(jumpLocs)
        # No delta functions, but check for higher order delta functions:
        if isempty(deltaMag) || isempty(deltaLoc)
            return cumsum(f.funPart)
        else
            return deltafun(cumsum(f.funPart), MStruct(deltaMag = deltaMag, deltaLoc = deltaLoc))
        end
    end

    # There are delta functions, which will introduce jumps. First take care of
    # the end points.
    dom = f.funPart.domain

    # If there is no delta function at the left end point, introduce a jump
    # of size 0 at the beginning:
    if jumpLocs[1] > dom[1]
        deltaLeft = false
        jumpVals = [zero(eltype(jumpVals)); jumpVals]
    else
        deltaLeft = true
    end

    # If there is no delta function at the right end point, introduce a jump
    # of size 0 at the end:
    if jumpLocs[end] < dom[2]
        deltaRight = false
        jumpVals = [jumpVals; zero(eltype(jumpVals))]
    else
        deltaRight = true
    end

    # If the only jumps are at the left or the right end point, i.e. there is
    # no delta function in the interior, integrate and leave. There are three
    # possibilities of this sort:
    nJumps = length(jumpLocs)
    p1 = nJumps == 1 && deltaLeft
    p2 = nJumps == 1 && deltaRight
    p3 = nJumps == 2 && deltaLeft && deltaRight
    if p1 || p2 || p3
        s = plus(cumsum(f.funPart), jumpVals[1])
        if isempty(deltaLoc) || isempty(deltaMag)
            return s
        else
            # (MATLAB calls deltafun(s, deltaMag, deltaLoc), passing the
            # magnitudes as DATA, which errors; the intended call is made.)
            return deltafun(s, MStruct(deltaMag = deltaMag, deltaLoc = deltaLoc))
        end
    end

    # Cell Array case:

    # Add end points to existing break points:
    breakPts = munique([f.funPart.domain; jumpLocs])

    # Get a cell array of funs via RESTRICT:
    funParts = _df_funcell(restrict(f.funPart, breakPts))

    # Initialize output:
    nfuns = length(funParts)
    g = Vector{Fun}(undef, nfuns)

    # Value of the previous fun at the right end point of its domain:
    prevFunVal = 0
    for k in 1:nfuns
        # Integrate the funPart and add the appropriate jump:
        fk = plus(plus(cumsum(funParts[k]), jumpVals[k]), prevFunVal)
        domk = fk.domain
        prevFunVal = feval(fk, domk[end])

        # Check whether there are delta functions in between the end points of
        # the current fun:
        idx = (deltaLoc .>= domk[1]) .& (deltaLoc .<= domk[2])
        lk = deltaLoc[idx]

        # Construct a DELTAFUN or a FUN:
        if any(idx)
            # Split end point delta functions, if exactly at the end-point and
            # if this fun is not the last fun:
            if k <= nfuns - 1 && lk[end] == domk[2]
                lastIdx = findlast(idx)
                deltaMag = copy(deltaMag)
                deltaMag[:, lastIdx] = deltaMag[:, lastIdx] / 2
            end
            mk = deltaMag[:, idx]
            g[k] = deltafun(fk, MStruct(deltaMag = mk, deltaLoc = lk))
        else
            g[k] = fk
        end
    end
    return g
end

# ---------------------------------------------------------------------- diff --
"""
    diff(f::DeltaFun, k=1)

Port of @deltafun/diff.m: k-th derivative.  The delta-function part is
differentiated by shifting `deltaMag` down by k rows.
"""
function diff(f::DeltaFun, k = nothing)
    # Trivial case of an empty DELTAFUN:
    isempty(f) && return f

    if _isemptyval(k)
        # Assume 1st derivative by default:
        k = 1
    elseif k == 0
        # Nothing to do here!
        return f
    end
    k = Int(k)

    f = copy(f)
    # Differentiate the funPart k times:
    f.funPart = diff(f.funPart, k)

    # Differentiate the distributional part k times. This just amounts to
    # shifting the magnitude matrix down by k rows by adding k zero rows at the
    # top.
    deltaMag = f.deltaMag
    m = size(deltaMag, 2)
    f.deltaMag = [zeros(eltype(deltaMag), k, m); deltaMag]

    # Simplify:
    return simplifyDeltas(f)
end

# -------------------------------------------------------------- innerProduct --
"""
    innerProduct(f, g)

Port of @deltafun/innerProduct.m: `<f, g>` for DeltaFun / ClassicFun
arguments (at least one a DeltaFun).  If delta functions of `f` and `g` share
a location, a signed infinity is returned.
"""
function _deltafun_innerProduct(f, g)
    # Trivial cases:
    if isempty(f) || isempty(g)
        return Float64[]
    end

    # Make sure both arguments are DELTAFUNS: (At least one must already be)
    if !(g isa DeltaFun)
        g = deltafun(g, nothing, nothing)
    elseif !(f isa DeltaFun)
        f = deltafun(f, nothing, nothing)
    end

    # The innerProduct has four contributions:
    # < (f + df) , (g + dg ) > = <f, g> + <df, g> + <dg, f> + <df, dg>

    # <df, dg>: If two delta functions are at the same location, compute the
    # appropriate infinity and return:
    fcomIdx, gcomIdx = sameDeltaLocs(f, g; nargout = 2)
    if any(fcomIdx)
        # If there is an overlap of locations, extract the columns
        # corresponding to the first overlap:
        fIdx = findfirst(fcomIdx)
        gIdx = findfirst(gcomIdx)
        df = f.deltaMag[:, fIdx]
        dg = g.deltaMag[:, gIdx]

        # Extract, the first non-zero product term:
        pref = chebfunpref()
        tol = pref.deltaPrefs.deltaTol
        i = findfirst(x -> abs(x) > tol, df)
        j = findfirst(x -> abs(x) > tol, dg)
        (i === nothing || j === nothing) && return Float64[]
        # Assign a signed infinity:
        return Inf * sign(df[i] * dg[j])
    end

    # Delta functions don't overlap: compute the components of the inner
    # product:
    funIP = innerProduct(f.funPart, g.funPart)                          # <f, g>
    dfIP = _deltafun_deltaInnerProduct(g.funPart, f.deltaMag, f.deltaLoc)  # <g, df>
    dgIP = _deltafun_deltaInnerProduct(f.funPart, g.deltaMag, g.deltaLoc)  # <f, dg>
    return funIP .+ dfIP .+ dgIP
end

# Inner product of a function G with delta functions.
function _deltafun_deltaInnerProduct(g, deltaMag, deltaLoc)
    # Handle the empty case:
    isempty(deltaLoc) && return 0

    # Compute the derivatives needed:
    m = size(deltaMag, 1)
    maxDiffOrder = m - 1
    rows = Vector{Any}(undef, m)
    rows[1] = vec([feval(g, deltaLoc);])
    for k in 1:maxDiffOrder
        g = diff(g)
        rows[k+1] = vec([feval(g, deltaLoc);])
    end
    T = promote_type(Float64, (eltype(r) for r in rows)...)
    G = zeros(T, m, length(deltaLoc))
    for k in 1:m
        G[k, :] = rows[k]
    end

    # The output is always a scalar double:
    deltaIP = 0
    v = ones(maxDiffOrder + 1)
    v[2:2:end] .= -1
    for k in eachindex(deltaLoc)
        # Apply the definition of inner product with delta functions:
        # <sum(ai dirac^(i)(x-xk)), f(x)> = sum ai*(-1)^i f^(i)(xk)
        ipk = transpose(v .* deltaMag[:, k]) * G[:, k]
        deltaIP = deltaIP + ipk
    end
    return deltaIP
end

innerProduct(f::DeltaFun, g::DeltaFun) = _deltafun_innerProduct(f, g)
for T in _DFClassic
    @eval begin
        innerProduct(f::DeltaFun, g::$T) = _deltafun_innerProduct(f, g)
        innerProduct(f::$T, g::DeltaFun) = _deltafun_innerProduct(f, g)
    end
end

# ---------------------------------------------------------------------- conv --
"""
    h = conv(f, g)

Port of @deltafun/conv.m: convolution of DeltaFun (or ClassicFun) objects,

    h(x) = ∫ f(t) g(x-t) dt,  x in [a + c, b + d].

Returns a `Vector{Fun}` (MATLAB cell array) of DeltaFuns/ClassicFuns on
non-overlapping subintervals.  (An empty input gives an empty DeltaFun.)
"""
function _deltafun_conv(f, g)
    # Return empty for an empty input:
    if isempty(f) || isempty(g)
        return DeltaFun()
    end

    if !(f isa DeltaFun)
        deltaMagF = zeros(0, 0)
        deltaLocF = Float64[]
        funF = f
    else
        f = simplifyDeltas(f)
        if f isa DeltaFun
            deltaMagF = f.deltaMag
            deltaLocF = f.deltaLoc
            funF = f.funPart
        else
            deltaMagF = zeros(0, 0)
            deltaLocF = Float64[]
            funF = f
        end
    end

    if !(g isa DeltaFun)
        deltaMagG = zeros(0, 0)
        deltaLocG = Float64[]
        funG = g
    else
        g = simplifyDeltas(g)
        if g isa DeltaFun
            deltaMagG = g.deltaMag
            deltaLocG = g.deltaLoc
            funG = g.funPart
        else
            deltaMagG = zeros(0, 0)
            deltaLocG = Float64[]
            funG = g
        end
    end

    # Extract the domains of f and g:
    domF = funF.domain
    domG = funG.domain
    a = domF[1]
    b = domF[end]
    c = domG[1]
    d = domG[end]

    # Get the threshold for deltafunctions:
    pref = chebfunpref()
    deltaTol = pref.deltaPrefs.deltaTol

    # Compute the convolution of funParts and append it to the output cell:
    h = _df_funcell(conv(funF, funG))

    # Remove zero funs for simplicity:
    h = h[[!iszero(hk) for hk in h]]

    # Get all the deltafunction contributions
    # (f + df) * (g + dg) = f*g + dg * (f + df) + df * (g + dg) - df * dg
    #                     = f*g + dg * (f + df/2) + df * (g + dg/2)

    # Contributions due to deltafunctions in F:
    # df * (g + dg/2):
    h = _deltafun_convDeltas(deltaMagF, deltaLocF, g, c, d, deltaTol, h)

    # Contributions due to delta functions in G:
    # dg * (f + df/2);
    h = _deltafun_convDeltas(deltaMagG, deltaLocG, f, a, b, deltaTol, h)

    # Check for emptiness:
    if isempty(h)
        return Fun[fun_constructor(0, MStruct(domain = [a, b]))]
    end

    # Make sure that h is a cell array with non-overlapping funs.

    # First extract the breakpints from funs forming h:
    breakPoints = munique(reduce(vcat, [vec(hk.domain) for hk in h]))

    # Coalesce breakpoints that are extremely close together.
    if any(isinf, breakPoints)
        tol = 2 * eps()  # hscale of functions on unbounded domains is 1.
    else
        tol = 2 * eps() * norm(breakPoints, Inf)
    end

    # TODO:  Take the average of points which are close together instead of
    # just picking one more or less arbitrarily?
    closeBreaks = abs.(Base.diff(breakPoints)) .< tol
    keep = trues(length(breakPoints))
    keep[1:length(closeBreaks)] .= .!closeBreaks
    breakPoints = breakPoints[keep]

    # Restrict each FUN to lie within the new breakpoints.
    nFuns = length(h)
    H = Fun[]
    deltaTol = pref.deltaPrefs.proximityTol
    for k in 1:nFuns
        hk = h[k]
        dom = hk.domain

        # The domain endpoints of each computed FUN must lie _exactly_ within
        # the set of breakpoints or RESTRICT will fail.
        idx1 = findall(abs.(breakPoints .- dom[1]) .< tol)
        idx2 = findall(abs.(breakPoints .- dom[2]) .< tol)
        hk = changeMap(hk, breakPoints[[idx1; idx2]])

        # If we just changed the map of a DELTAFUN, the locations of deltas at
        # the domain endpoints also need to be updated.
        if hk isa DeltaFun
            deltaLoc = copy(hk.deltaLoc)
            domk = hk.domain
            if !isempty(deltaLoc)
                if abs(deltaLoc[1] - domk[1]) < deltaTol
                    deltaLoc[1] = domk[1]
                end
                if abs(deltaLoc[end] - domk[2]) < deltaTol
                    deltaLoc[end] = domk[2]
                end
                hk = copy(hk)
                hk.deltaLoc = deltaLoc
            end
        end

        # Do the restriction.
        hk = restrict(hk, breakPoints[idx1[1]:idx2[1]])
        append!(H, _df_funcell(hk))
    end

    # If H has the same number of funs, nothing further needs to be done:
    if length(H) == length(breakPoints) - 1
        return h
    end

    # H has more funs as a result of restrict. Re-initialize h with 0 BNDFUNS:
    nFuns = length(breakPoints) - 1
    h = Fun[]
    for k in 1:nFuns
        data = MStruct(domain = breakPoints[k:k+1])
        push!(h, bndfun(0, data))
    end

    # Loop through H and add each fun to the relevant domain piece in h:
    for k in eachindex(H)
        hk = H[k]
        dom = hk.domain
        if abs(dom[2] - dom[1]) > tol
            idx = findfirst(==(dom[1]), breakPoints)
            h[idx] = plus(h[idx], hk)
        end
    end
    return h
end

# H = CONVDELTAS() convolves the function G with deltafunctions described by
# deltaMagF and deltaLocF. G originally lives on [c, d] and the output is
# returned in H. This function is called twice so deltafunctions in g are
# scaled by half to get the correct delta-delta contributions.
function _deltafun_convDeltas(deltaMagF, deltaLocF, g, c, d, deltaTol, h)
    h = copy(h)
    m, n = size(deltaMagF)
    # Loop through the delta function matrix:
    for i in 1:m
        for j in 1:n
            if abs(deltaMagF[i, j]) > deltaTol
                # Take appropriate derivative, scale and shift the function:
                hij = mtimes(deltaMagF[i, j], changeMap(diff(g, i - 1), deltaLocF[j] .+ [c, d]))
                # The half below is to make sure that delta-delta interaction
                # is not counted twice:
                if hij isa DeltaFun
                    hij = copy(hij)
                    hij.deltaMag = hij.deltaMag / 2
                end

                # If the result is non-zero, append it:
                if !iszero(hij)
                    push!(h, hij)
                end
            end
        end
    end
    return h
end

conv(f::DeltaFun, g::DeltaFun) = _deltafun_conv(f, g)
for T in _DFClassic
    @eval begin
        conv(f::DeltaFun, g::$T) = _deltafun_conv(f, g)
        conv(f::$T, g::DeltaFun) = _deltafun_conv(f, g)
    end
end

# ------------------------------------------------------------------ restrict --
"""
    restrict(f::DeltaFun, s)

Port of @deltafun/restrict.m: restrict `f` to `[s[1], s[2]]`; if
`length(s) > 2` return a `Vector{Fun}` with `f` restricted to each
subinterval.  Delta functions exactly at interior break points are split in
half between the adjacent pieces.
"""
function restrict(f::DeltaFun, s)
    # Deal with empty case:
    isempty(f) && return f

    # Get the domain:
    dom = domain(f)
    a = dom[1]
    b = dom[2]

    # If the first or the last break points is very close to the original
    # domain, merge it:
    s = Float64.(vec([s;]))
    pref = chebfunpref()
    tol = pref.deltaPrefs.proximityTol
    if abs(s[1] - a) < tol
        s[1] = a
    end
    if abs(s[end] - b) < tol
        s[end] = b
    end
    # Check if s is actually a subinterval:
    if s[1] < a || s[end] > b || any(Base.diff(s) .<= 0)
        cheb_error("CHEBFUN:DELTAFUN:restrict:badInterval", "Not a valid subinterval.")
    elseif length(s) == 2 && s == [a, b]
        # Nothing to do here!
        return f
    end

    # Restrict the funPart:
    restrictedFunParts = _df_funcell(restrict(f.funPart, s))

    # Loop over each of the new subintervals, make a DELTAFUN and store it:
    numFuns = length(s) - 1
    g = Vector{Fun}(undef, numFuns)
    for k in 1:numFuns
        funPart = restrictedFunParts[k]

        idx = (f.deltaLoc .>= s[k]) .& (f.deltaLoc .<= s[k+1])
        deltaLoc = f.deltaLoc[idx]
        deltaMag = f.deltaMag[:, idx]

        # If there are delta functions at a break point, divide them by two.
        # Each adjacent fun will get half the contribution. The first break
        # point of the first fun and the last break point of the last fun do
        # not get divided by half.
        if !isempty(deltaLoc)
            if deltaLoc[1] == s[k]
                if k != 1
                    deltaMag[:, 1] = deltaMag[:, 1] / 2
                end
            end
            if deltaLoc[end] == s[k+1]
                if k != numFuns
                    deltaMag[:, end] = deltaMag[:, end] / 2
                end
            end
        end

        # Construct the new deltafun:
        if isempty(deltaLoc)
            g[k] = funPart
        else
            g[k] = deltafun(funPart, MStruct(deltaMag = deltaMag, deltaLoc = deltaLoc))
        end
    end

    # Return a DELTAFUN or CLASSICFUN if only one subinterval is requested:
    return length(s) == 2 ? g[1] : g
end

# --------------------------------------------------------------------- roots --
"""Port of @deltafun/roots.m: roots of the funPart (options passed on)."""
function roots(f::DeltaFun, varargin...; kw...)
    f.funPart === nothing && return Float64[]
    return roots(f.funPart, varargin...; kw...)
end

# ---------------------------------------------------------- min / max --------
"""
    vals, pos = minandmax(f::DeltaFun)

Port of @deltafun/minandmax.m: `vals = [min; max]` of the funPart, replaced by
`-Inf`/`Inf` (located at the first such delta function) where `f` has
negative/positive delta functions.  Derivatives of delta functions have no
effect.
"""
function minandmax(f::DeltaFun)
    # Check for the empty case:
    isempty(f) && return Float64[], Float64[]

    # Take the minandmax of the funPart:
    vals, pos = minandmax(f.funPart)
    vals = copy(vals)
    pos = copy(pos)

    f = simplifyDeltas(f)
    # Deal with the case when there are delta functions:
    # NOTE: Higher order delta functions have no effect on maxima or minima of
    # the function.
    if f isa DeltaFun
        deltaMag = f.deltaMag          # All delta functions in f.
        deltaFuns = deltaMag[1, :]     # zeroth order delta functions.
        deltaLoc = f.deltaLoc

        posIdx = findall(x -> real(x) > 0, deltaFuns)
        negIdx = findall(x -> real(x) < 0, deltaFuns)

        # If there is a positive delta function, maxima is Inf:
        if !isempty(posIdx)
            vals = _df_promote_inf(vals)
            vals[2] = Inf
            loc = deltaLoc[posIdx]
            pos[2] = loc[1]
        end

        # If there is a negative delta function, minima is Inf:
        if !isempty(negIdx)
            vals = _df_promote_inf(vals)
            vals[1] = -Inf
            loc = deltaLoc[negIdx]
            pos[1] = loc[1]
        end
    end
    return vals, pos
end
_df_promote_inf(v::AbstractArray{<:AbstractFloat}) = v
_df_promote_inf(v::AbstractArray{<:Complex}) = v
_df_promote_inf(v::AbstractArray) = float.(v)

"""
    maximum(f::DeltaFun)  /  maxVal, maxPos = findmax(f::DeltaFun)

Port of @deltafun/max.m (global maximum, via `minandmax`).
"""
function findmax(f::DeltaFun)
    # To avoid code duplication, we simply call MINANDMAX():
    vals, pos = minandmax(f)
    return _df_row(vals, 2), _df_row(pos, 2)
end
maximum(f::DeltaFun) = findmax(f)[1]

"""
    minimum(f::DeltaFun)  /  minVal, minPos = findmin(f::DeltaFun)

Port of @deltafun/min.m (global minimum, via `minandmax`).
"""
function findmin(f::DeltaFun)
    # To avoid code duplication, we simply call MINANDMAX():
    vals, pos = minandmax(f)
    return _df_row(vals, 1), _df_row(pos, 1)
end
minimum(f::DeltaFun) = findmin(f)[1]

# MATLAB `A(k, :)` of a 2 x m result: a scalar for m == 1, else a 1 x m row.
function _df_row(A::AbstractArray, k::Integer)
    A isa AbstractVector && return A[k]
    r = A[k:k, :]
    return length(r) == 1 ? r[1] : r
end

# ----------------------------------------------------------------- changeMap --
"""
    changeMap(f::DeltaFun, newdom)

Port of @deltafun/changeMap.m: map `f` linearly from its domain `[a, b]` to
`newdom = [c, d]` (funPart and delta locations).
"""
function changeMap(f::DeltaFun, newdom)
    # Store the old mapping:
    oldMapping = f.funPart.mapping

    f = copy(f)
    # Map the funPart:
    f.funPart = changeMap(f.funPart, newdom)

    # Grab the new mapping:
    newMapping = f.funPart.mapping

    # Map the deltaLocs:
    f.deltaLoc = newMapping.For(oldMapping.Inv(f.deltaLoc))
    return f
end

# -------------------------------------------------------------------- flipud --
"""Port of @deltafun/flipud.m: `g(x) = f(-x)` (in the mapped sense)."""
function flipud(f::DeltaFun)
    isempty(f) && return f

    f = copy(f)
    # Flip the funPart:
    f.funPart = flipud(f.funPart)
    if !isempty(f.deltaLoc)
        # Map deltaMag to [-1, 1]:
        inverseMap = f.funPart.mapping.Inv
        loc = inverseMap(f.deltaLoc)
        # Location is a vector, so flipud translates into fliplr:
        loc = reverse(-loc)
        f.deltaMag = reverse(f.deltaMag; dims = 2)
        # Map back the locations:
        forwardMap = f.funPart.mapping.For
        f.deltaLoc = forwardMap(loc)
    end
    return f
end

# ------------------------------------------------------------------ simplify --
"""
    simplify(f::DeltaFun, args...)

Port of @deltafun/simplify.m: simplify the funPart and remove trivial delta
functions (`simplifyDeltas(f, args...)`).
"""
function simplify(f::DeltaFun, varargin...)
    f = copy(f)
    f.funPart = simplify(f.funPart, varargin...)
    return simplifyDeltas(f, varargin...)
end
