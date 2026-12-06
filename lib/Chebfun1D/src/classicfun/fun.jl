# Port of the abstract class @fun: fun.constructor, fun.detectEdge, merge,
# extractBoundaryRoots, issmooth, isunbnd, jaccoeffs, legcoeffs, normest.

# ------------------------------------------------------------- helpers ------
# MATLAB `isempty(data)` for the optional DATA argument of constructors (a 1x1
# struct with no fields is NOT empty in MATLAB).
_cf_isemptydata(d) = d === nothing || (d isa AbstractArray && isempty(d))

# MATLAB `isempty(op)` for the OP argument of constructors.
_cf_isemptyop(op) = op === nothing || (op isa AbstractArray && isempty(op)) ||
                 (op isa OneFun && isempty(op))

# MATLAB `any(x)` for a vector (NaNs are ignored, as in MATLAB).
_cf_anynz(x) = x !== nothing && any(v -> !(v isa Number && isnan(v)) && v != 0, x)

# MATLAB `isa(x, 'double')` for numeric arguments (Julia integer literals are
# accepted since MATLAB literals are doubles; Bool and unsigned integers are
# not doubles).
_cf_isdouble(x::Union{AbstractFloat,Signed,Complex{<:Union{AbstractFloat,Signed,Bool}}}) = true
_cf_isdouble(x::AbstractArray{<:Union{AbstractFloat,Signed,Complex{<:Union{AbstractFloat,Signed,Bool}}}}) = true
_cf_isdouble(x::AbstractArray) = isempty(x) && !(eltype(x) <: Union{Bool,Unsigned})
_cf_isdouble(x) = false

# MATLAB class name for error messages.
_cf_mclass(x::Bool) = "logical"
_cf_mclass(x::AbstractArray{Bool}) = "logical"
_cf_mclass(x::Union{Float64,AbstractArray{Float64},ComplexF64,AbstractArray{ComplexF64}}) = "double"
_cf_mclass(x::AbstractString) = "char"
_cf_mclass(x::Number) = lowercase(string(typeof(x)))
_cf_mclass(x::AbstractArray) = lowercase(string(eltype(x)))
_cf_mclass(x) = lowercase(string(nameof(typeof(x))))

# MATLAB numbers are doubles: convert numeric arguments (Julia Ints, Int
# arrays, ranges) to floating point before passing them on.
_cf_float(x::Number) = float(x)
_cf_float(x::AbstractArray{<:Number}) = float.(collect(x))

# Ranges are collected (lazy float ranges differ from MATLAB in the last bit).
_cf_arr(x::AbstractRange) = collect(x)
_cf_arr(x) = x

# First output of a function that may return a tuple of outputs.
_cf_first(x::Tuple) = x[1]
_cf_first(x) = x

# Evaluate an op at a column of points, always returning an n x m Matrix.
_cf_evalcol(op, x::Number) = _cf_evalcol(op, [float(x)])
_cf_evalcol(op, x::AbstractVector) = evalop(op, collect(x))
_cf_evalcol(op::Union{OneFun,Fun}, x::AbstractVector) = feval_mat(op, collect(x))

# ----------------------------------------------------------- constructor ----
"""
    fun_constructor(op, data=MStruct(), pref=chebfunpref())

Port of `fun.constructor`: returns `op` if it is already a `Fun`, otherwise
calls `classicfun_constructor(op, data, pref)`.
"""
Base.@nospecializeinfer function fun_constructor(@nospecialize(op = nothing), data = nothing, pref = nothing)
    if _cf_isemptydata(data)
        data = MStruct()
    end
    # Forward concrete preferences to the constructor that uses them.
    pref = pref isa ChebfunPref ? pref : chebfunpref(pref)
    if op isa Fun
        # OP is already a FUN!
        return op
    end
    return classicfun_constructor(op, data, pref)
end

# ------------------------------------------------------------ detectEdge ----
"""
    fun_detectEdge(f, op, hscale, vscale, pref) -> edge

Port of `fun.detectEdge` (Pachon, Platte and Trefethen, "Piecewise smooth
chebfuns", IMA J. Numer. Anal., 2010).  Detects a blowup in the first, second,
third or fourth derivative of `op` in the domain of the FUN `f`.  If no edge is
detected the midpoint of the domain is returned.
"""
Base.@nospecializeinfer function fun_detectEdge(f, @nospecialize(op), hscale, vscale, pref)
    # Get the domain:
    dom = Float64.(collect(f.domain))

    # We do not allow an edge at the edge of unbounded domains:
    allowEdgeAtBdy = isfinite.(dom)

    exps = get(f, :exponents)

    # Locate the edges/splitting locations:
    if all(isfinite, dom)
        # bounded domain
        forHandle = x -> x
        derHandle = x -> 0 .* x .+ 1
        if _cf_anynz(exps)
            # Compensating for exponents:
            op0 = op
            d1, d2, e1, e2 = dom[1], dom[2], exps[1], exps[2]
            op = VecOp(x -> evalop(op0, x) ./ (mpower.(x .- d1, e1) .* mpower.(d2 .- x, e2)))
        end
    else
        # unbounded domain
        forHandle = f.mapping.For
        derHandle = f.mapping.Der
        dom = [-1 + eps(), 1 - eps()]
        op0 = op
        op = VecOp(x -> evalop(op0, forHandle(x)))
        if _cf_anynz(exps)
            # nonzero exponents
            op1 = op
            e1, e2 = exps[1], exps[2]
            op = VecOp(x -> evalop(op1, x) .* (mpower.(x .+ 1, e1) .* mpower.(1 .- x, e2)))
        end
    end

    # Take the maximum of the vscales if a vector is given:
    vscale = mmax(vscale)

    # Call the main routine:
    edge = _fun_detectedgeMain(op, dom, vscale, hscale, derHandle, pref)

    # Tidy the results:
    htol = 1e-14 * hscale
    # If the edge is at the end of the domain, move it in by 1% (unless at
    # +/- inf):
    if edge !== nothing && abs(dom[1] - edge) <= htol
        if allowEdgeAtBdy[1]
            edge = dom[1] + (dom[2] - dom[1]) / 100
        else
            edge = nothing  # Bisect if at infinity.
        end
    elseif edge !== nothing && abs(dom[2] - edge) <= htol
        if allowEdgeAtBdy[2]
            edge = dom[2] - (dom[2] - dom[1]) / 100
        else
            edge = nothing  # Bisect if at infinity.
        end
    end

    # If we didn't detect an edge, then bisect:
    if edge === nothing
        edge = (dom[1] + dom[2]) / 2
    end

    # Map the edge back to the physical domain:
    return forHandle(edge)
end

Base.@nospecializeinfer function _fun_detectedgeMain(@nospecialize(op), dom, vscale, hscale,
                                                  @nospecialize(derHandle = x -> 0 .* x .+ 1), pref = chebfunpref())
    # Assume no edge is found:
    edge = nothing

    numTestDers = 4   # Maximum number of derivatives to be tested.
    gridSize1 = 50    # Grid size for 1st finite difference computations.
    gridSize234 = 15  # Grid size for higher derivative computations in loop.

    # Compute norm_inf of first numTestDers derivatives.
    new_a, new_b, maxDer = _fun_findMaxDer(op, dom, numTestDers, gridSize1, derHandle)

    # Keep track of endpoints:
    ends = [new_a[numTestDers], new_b[numTestDers]]

    # Main loop:
    checkBlowUp = mtrue(pref.blowup)
    while (maxDer[numTestDers] != Inf) && !isnan(maxDer[numTestDers]) &&
          ((ends[2] - ends[1]) > eps() * hscale)

        # Keep track of previous max derivatives:
        maxDerPrev = maxDer[1:numTestDers]

        # Compute maximum derivatives on interval:
        new_a, new_b, maxDer = _fun_findMaxDer(op, ends, numTestDers, gridSize234, derHandle)
        # Choose how many derivatives to test in this iteration:
        k = 1:numTestDers
        idx = findfirst((maxDer .> (5.5 .- collect(k)) .* maxDerPrev) .&
                        (maxDer .> 10 .* vscale ./ mpower.(hscale, Float64.(k))))

        if idx === nothing
            # Derivatives are not growing; return edge = [].
            return nothing
        end
        numTestDers = idx
        if (numTestDers == 1) && ((ends[2] - ends[1]) < 1e-3 * hscale)
            # Blow up in first derivative; use findjump().
            return _fun_findJump(op, ends, vscale, hscale, derHandle)
        end

        # Edge is within this interval. Now repeat process.
        ends = [new_a[numTestDers], new_b[numTestDers]]

        # If the function value turns out to be very large between ENDS, then
        # there might be a blowing up point.
        if checkBlowUp && mtrue(abs.(_cf_evalcol(op, (ends[1] + ends[2]) / 2)) .> 1e2 * vscale)
            blowUpPoint = _fun_findBlowup(op, ends, gridSize1, gridSize234, vscale)
            if blowUpPoint === nothing
                checkBlowUp = false
            else
                return blowUpPoint
            end
        end
    end

    return (ends[1] + ends[2]) / 2
end

# Detect blowup in first the derivative and use bisection to locate the edge.
Base.@nospecializeinfer function _fun_findJump(@nospecialize(op), dom, vscale, hscale, derHandle)
    a = dom[1]
    b = dom[2]

    # Assume no edge has been found:
    edge = nothing

    # Compute values at ends:
    y = _cf_evalcol(op, [a, b])
    ya = y[1:1, :]
    yb = y[2:2, :]

    # Estimate max abs of the derivative:
    maxDer = abs.(ya .- yb) ./ ((b - a) * derHandle(b + a) / 2)

    # If derivative is very small, this is probably a false edge.
    if mtrue(maxDer .< 1e-5 * vscale / hscale)
        return edge
    end

    # Keep track how many times derivative stopped growing:
    cont = 0

    # Estimate edge location:
    e1 = (b + a) / 2

    # Force loop
    e0 = e1 + 1

    # Main loop: (Note that maxd = inf whenever dx < realmin)
    while ((cont < 2) || any(==(Inf), maxDer)) && (e0 != e1)
        # Evaluate OP at c, the center of the interval [a,b]:
        c = (a + b) / 2
        yc = _cf_evalcol(op, c)

        # Find the undivided difference on each side of interval
        dyl = mmax(vec(abs.(yc .- ya) ./ derHandle((a + c) / 2)))
        dyr = mmax(vec(abs.(yb .- yc) ./ derHandle((b + c) / 2)))

        # Keep track of maximum value:
        maxd1 = maxDer

        if dyl > dyr
            # Blow-up seems to be in [a,c]. Bisect:
            b = c
            yb = yc
            # Update maxd:
            maxDer = dyl / (b - a)
        else
            # Blow-up seems to be in [c,b]. Bisect:
            a = c
            ya = yc
            # Update maxd:
            maxDer = dyr / (b - a)
        end

        # Update edge location:
        e0 = e1
        e1 = (a + b) / 2

        # Test must fail twice before breaking the loop:
        if mtrue(maxDer .< maxd1 .* 1.5)
            cont = cont + 1
        end
    end

    if (e0 - e1) <= 2 * eps(e0)
        # Look at the floating point at the right:
        yright = _cf_evalcol(op, b + eps(b))
        # If there is a small jump, that is it!
        if mtrue(abs.(yright .- yb) .> eps() * 100 * vscale)
            edge = b
        else
            edge = a
        end
    end

    return edge
end

# Compute the norm_inf of derivatives 1:nder of f.
Base.@nospecializeinfer function _fun_findMaxDer(@nospecialize(op), dom, numTestDers, gridSize, derHandle)
    a = dom[1]
    b = dom[2]

    # Initial setup:
    maxDer = zeros(numTestDers)
    na = a .* ones(numTestDers)
    nb = b .* ones(numTestDers)

    # Generate FD grid points and values
    dx = (b - a) / (gridSize - 1)
    x = [a .+ collect(0:gridSize-2) .* dx; b]
    y = _cf_evalcol(op, x)

    # Main loop (through derivatives), undivided differences:
    dy = y
    for j in 1:numTestDers
        dy = dy[2:end, :] .- dy[1:end-1, :]
        x = (x[1:end-1] .+ x[2:end]) ./ 2
        dydH = mmaximum(abs.(dy ./ derHandle(x)); dims = 2)
        maxDer[j], ind = mfindmax(vec(dydH))
        if ind > 1
            na[j] = x[ind-1]
        end
        if ind < length(x) - 1
            nb[j] = x[ind+1]
        end
    end

    if mpower(dx, numTestDers) <= eps(0.0)
        # Avoid divisions by zero!
        maxDer = Inf .+ maxDer
    else
        # Get norm_inf of derivatives.
        maxDer = maxDer ./ mpower.(dx, collect(1.0:numTestDers))
    end

    return na, nb, maxDer
end

# Detects blowup location in function values.
Base.@nospecializeinfer function _fun_findBlowup(@nospecialize(op), dom, gridSize1, gridSize234, vscale)
    a = dom[1]
    b = dom[2]

    # Evaluate OP at the ends of [a, b]:
    x = [a, b]
    y = vec(abs.(_cf_evalcol(op, x)))
    ya = y[1]
    yb = y[2]

    # If the current interval is large:
    while (b - a) > 1e7 * eps(a)
        a, b, ya, yb = _fun_zoomIn(op, a, b, ya, yb, gridSize1)
    end

    # If the interval is now of medium size:
    while (b - a) > 50 * eps(a)
        a, b, ya, yb = _fun_zoomIn(op, a, b, ya, yb, gridSize234)
    end

    # If the interval is small now:
    while (b - a) >= 4 * eps(a)
        # Sampling points:
        x = linspace(a, b, 4)

        # Get the function values at the sampling points:
        yv = abs.(_cf_evalcol(op, x[2:end-1]))
        y = [ya; vec(yv); yb]

        # Compare the function values at the two interior points:
        if y[2] > y[3]
            b = x[3]
            yb = y[3]
        else
            a = x[2]
            ya = y[2]
        end
    end

    # Locate the maximum function value, which is the blow-up point:
    maxy, ind = mfindmax(y)
    blowUpPoint = x[ind]

    # However, if the function at the edge is not that big then it might be a
    # fake blow-up point:
    if maxy < 1e5 * vscale
        blowUpPoint = nothing
    end

    return blowUpPoint
end

# Narrow down the interval in which the blow-up point is located.
Base.@nospecializeinfer function _fun_zoomIn(@nospecialize(op), a, b, ya, yb, gridSize)
    # Sampling points:
    x = linspace(a, b, gridSize)

    # Get the function values at the sampling points:
    yv = abs.(_cf_evalcol(op, x[2:end-1]))
    y = [ya; vec(yv); yb]

    # Locate the maximum point:
    _, ind = mfindmax(abs.(y))

    # Check where the maximum occurs:
    if ind == 1
        # If the maximum occurs at the left endpoint:
        b = x[3]
        yb = y[3]
    elseif ind == gridSize
        # If the maximum occurs at the right endpoint:
        a = x[gridSize-2]
        ya = y[gridSize-2]
    else
        # If the maximum occurs at any interior points:
        a = x[ind-1]
        ya = y[ind-1]
        b = x[ind+1]
        yb = y[ind+1]
    end

    return a, b, ya, yb
end

# ---------------------------------------------------------------- merge -----
"""
    h = merge(f::Fun, g::Fun, vscale=0, hscale=..., pref=chebfunpref())
    h, ishappy = merge(f, g, ...; nargout=2)

Port of @fun/merge.m: attempt to merge two FUN objects on neighbouring
domains into a single FUN on the combined domain.  With `nargout < 2` a
warning is issued if the merge is not successful.
"""
function Base.merge(f::Fun, g::Fun, vscale = nothing, hscale = nothing, pref = nothing;
                    nargout::Int = 1)
    # Extract domain info:
    domF = Float64.(collect(f.domain))
    domG = Float64.(collect(g.domain))
    dom = [domF; domG]
    newDom = dom[[1, end]]

    # Parse inputs:
    if vscale === nothing || (vscale isa AbstractArray && isempty(vscale))
        vscale = 0.0
    end
    if hscale === nothing || (hscale isa AbstractArray && isempty(hscale))
        hscale = mnorm(dom[isfinite.(dom)], Inf)
    end
    pref = pref === nothing ? chebfunpref() : copy(pref)
    tol = mmax(pref.chebfuneps)

    # Blowup detection is turned off in order to avoid the occurrence of
    # spurious poles inside an interval where a piecewise function was
    # originally smooth.
    pref.blowup = false

    # Check the domains:
    if abs(domF[2] - domG[1]) > hscale * tol
        cheb_error("CHEBFUN:FUN:merge:domains", "F and G must be on consecutive domains.")
    end

    # Assign new domain, vscale, and hscale to a data struct to pass to
    # constructor:
    data = MStruct(domain = newDom, vscale = vscale, hscale = hscale)

    # Grab the correct exponents:
    if issing(f) && issing(g)
        expsF = get(f, :exponents)
        expsG = get(g, :exponents)
        data.exponents = [expsF[1], expsG[2]]
    elseif issing(f)
        expsF = get(f, :exponents)
        data.exponents = [expsF[1], 0.0]
    elseif issing(g)
        expsG = get(g, :exponents)
        data.exponents = [0.0, expsG[2]]
    end

    # Attempt to form a merged FUN:
    h = fun_constructor(VecOp(x -> _fun_merge_myFun(x, f, g, dom)), data, pref)

    ishappy = get(h, :ishappy)
    if !ishappy && nargout < 2
        cheb_warn("CHEBFUN:FUN:merge:unsuccessful",
                  "Attempted merge was unnsuccessful with $(length(h)) points.")
    end

    return nargout < 2 ? h : (h, ishappy)
end

# MYFUN(X, F, G, DOM) evaluates F or G, depending in which domain X lies.
function _fun_merge_myFun(x, f, g, dom)
    x = collect(x)
    idxF = x .<= dom[2]
    idxG = x .>= dom[3]
    yF = any(idxF) ? feval_mat(f, x[idxF]) : nothing
    yG = any(idxG) ? feval_mat(g, x[idxG]) : nothing
    m = yF !== nothing ? size(yF, 2) : (yG !== nothing ? size(yG, 2) : 1)
    T = Float64
    yF !== nothing && (T = promote_type(T, eltype(yF)))
    yG !== nothing && (T = promote_type(T, eltype(yG)))
    y = zeros(T, length(x), m)
    # Evaluate F:
    if yF !== nothing
        y[idxF, :] = yF
    end
    # Evaluate G:
    if yG !== nothing
        y[idxG, :] = yG
    end
    return y
end

# ------------------------------------------------ extractBoundaryRoots ------
"""
    extractBoundaryRoots(f::ClassicFun)

Port of @fun/extractBoundaryRoots.m: returns a FUN whose ONEFUN's smooth part
is free of roots at -1 and 1; these roots are represented by exponents (the
ONEFUN becomes a SINGFUN).
"""
function extractBoundaryRoots(f::ClassicFun)
    # Get the boundary values:
    endVals = [rowmat(get(f, :lval)); rowmat(get(f, :rval))]
    tol = 2e1 * eps() .* rowmat(get(f, :vscale))

    if any(abs.(endVals) .< repeat(tol, 2, 1))
        f = copy(f)
        if issmooth(f)
            # If F is a SMOOTHFUN, call EXTRACTBOUNDARYROOTS@SMOOTHFUN:
            onefun, rootsLeft, rootsRight = extractBoundaryRoots(f.onefun)
            f.onefun = onefun
            data = MStruct(exponents = Float64[vec(rootsLeft); vec(rootsRight)])
            h = singfun(f.onefun, data)
            f.onefun = h
        elseif issing(f)
            # If F is a SINGFUN, call EXTRACTBOUNDARYROOTS@SINGFUN:
            f.onefun = _cf_first(extractBoundaryRoots(f.onefun))
        end
    end

    return f
end

# ------------------------------------------------------------ small ones ----
"""Port of @fun/issmooth.m: true if the ONEFUN of `f` is a SMOOTHFUN."""
issmooth(f::ClassicFun) = f.onefun isa SmoothFun

"""Port of @fun/isunbnd.m: true if `f` is defined on an unbounded domain."""
isunbnd(f::ClassicFun) = any(isinf, f.domain)

"""Port of @fun/jaccoeffs.m."""
jaccoeffs(f::ClassicFun, args...) = jaccoeffs(f.onefun, args...)

"""Port of @fun/legcoeffs.m."""
legcoeffs(f::ClassicFun, args...) = legcoeffs(f.onefun, args...)

"""Port of @fun/normest.m (and @classicfun/normest.m): estimate of the Inf-norm."""
normest(f::ClassicFun) = normest(f.onefun)
