# Port of @singfun/singfun.m (class constructor, with its subfunctions
# singOp2SmoothOp and parseDataInputs) and of the static methods
# constructSmoothPart.m, findSingExponents.m, findPoleOrder.m,
# findSingOrder.m, make.m, smoothFun2SingFun.m, zeroSingFun.m; plus the
# instance methods singFun2SmoothFun.m, issmooth.m and isPeriodicTech.
#
# A SINGFUN represents  f(x) = s(x) (1+x)^a (1-x)^b  on [-1, 1], with s a
# SMOOTHFUN (`f.smoothPart`) and [a, b] = `f.exponents`.
#
# Naming of the MATLAB static methods:
#   singfun.constructSmoothPart -> singfun_constructSmoothPart
#   singfun.findSingExponents   -> singfun_findSingExponents
#   singfun.findPoleOrder       -> singfun_findPoleOrder
#   singfun.findSingOrder       -> singfun_findSingOrder
#   singfun.make                -> make(SingFun, ...)
#   singfun.smoothFun2SingFun   -> singfun_smoothFun2SingFun
#   singfun.zeroSingFun         -> singfun_zeroSingFun

"""Empty SINGFUN (MATLAB `singfun()`)."""
SingFun() = SingFun(nothing, Float64[])

# Scalar of a 1x1 result (vscale, lval, sum, ... of a scalar-valued tech).
_sf_scalar(x::Number) = x
_sf_scalar(x::AbstractArray) = x[1]

"""
    singfun()
    singfun(op)
    singfun(op, data, pref=nothing)

MATLAB constructor `singfun(op, data, pref)` (port of @singfun/singfun.m).

* `op`: a function (evaluated pointwise; `VecOp` for vectorised functions), a
  SMOOTHFUN, or numeric values.  With a single argument a SINGFUN is returned
  unchanged and a SMOOTHFUN is upgraded to a SINGFUN with zero exponents.
* `data` (MStruct, or `nothing`): `data.exponents` (1x2, entries may be NaN to
  be determined) and `data.singType` (2-vector of strings among "none",
  "pole", "sing", "root"; default `pref.blowupPrefs.defaultSingType`).  Other
  fields (`vscale`, `hscale`) are passed to the SMOOTHFUN constructor.
* `pref`: a ChebfunPref or an MStruct of preferences.
"""
singfun() = SingFun()
Base.@nospecializeinfer function singfun(@nospecialize(op))
    # Leave SINGFUN OPs alone, and upgrade SMOOTHFUN OPs to SINGFUNs.
    if op isa SingFun
        return op
    elseif op isa SmoothFun
        return SingFun(op, [0.0, 0.0])
    end
    return _singfun_construct(op, nothing, nothing)
end
singfun(@nospecialize(op), data, pref = nothing) = _singfun_construct(op, data, pref)

_sf_isemptyarg(x) = x === nothing || (x isa AbstractArray && isempty(x)) ||
                    (x isa MStruct && isempty(x))

Base.@nospecializeinfer function _singfun_construct(@nospecialize(op), data, pref)
    # Parse inputs.
    data = _sf_isemptyarg(data) ? MStruct() : copy(data)
    pref = _sf_isemptyarg(pref) ? chebfunpref() : chebfunpref(pref)
    data = singfun_parseDataInputs(data, pref)

    # Find exponents.
    if !_isemptyval(data.exponents)
        exps = data.exponents
        # Check values of supplied exponents.
        if !(exps isa AbstractArray{<:Real}) || length(exps) != 2 ||
           !(ndims(exps) == 1 || size(exps) == (1, 2))
            cheb_error("CHEBFUN:SINGFUN:singfun:badExponents",
                       "Exponents must be a 1x2 vector of doubles.")
        end
        exps = Float64.(vec(exps))
        # If any of EXPONENTS is NaN, try to determine:
        maskNaN = isnan.(exps)
        if any(maskNaN)
            tmpExps = singfun_findSingExponents(op, data.singType)
            exps[maskNaN] = tmpExps[maskNaN]
        end
        data.exponents = exps
        exponents = copy(exps)
    else
        # Exponents not given.  Determine them.
        exponents = singfun_findSingExponents(op, data.singType)
    end

    # Make sure that op is a function handle, a smoothfun, or numeric.
    if !(isnumeric_op(op) || op isa Function || op isa SmoothFun)
        cheb_error("CHEBFUN:SINGFUN:singfun:badOp",
                   "First argument must be a function handle or a SMOOTHFUN, not a $(typeof(op)).")
    end

    # Check to avoid array-valued operators.
    if (isnumeric_op(op) && size(op, 2) > 1) ||
       (!isnumeric_op(op) && size(evalop(op, [0.0]), 2) > 1)
        cheb_error("CHEBFUN:SINGFUN:singfun:arrayValued",
                   "SINGFUN does not support array-valued construction.")
    end

    # Extrapolate when the given function blows up.
    if any(exponents .< 0)
        pref.techPrefs.extrapolate = true
    end

    # Construct the smoothPart.
    if op isa SmoothFun
        # smoothPart was handed to us.
        smoothPart = op
    elseif isnumeric_op(op)
        # Constructing from numeric.  No function handle to modify.
        smoothPart = singfun_constructSmoothPart(op, data, pref)
    else
        # Loosen tolerance:
        if any(exponents .!= 0)
            pref.chebfuneps = max(pref.chebfuneps, 1e-14)
        end
        # Construct new function handle by factoring out singular terms from
        # the operator based on the values in exponents.
        smoothOp = _singfun_singOp2SmoothOp(op, exponents)
        smoothPart = singfun_constructSmoothPart(smoothOp, data, pref)
    end
    return SingFun(smoothPart, exponents)
end

"""
Port of the subfunction `singOp2SmoothOp` of singfun.m: the operator
`x -> op(x) ./ ((1+x).^a .* (1-x).^b)` (vectorised).
"""
function _singfun_singOp2SmoothOp(op, exponents)
    a = exponents[1]
    b = exponents[2]
    if a != 0 && b != 0
        # Both exponents are non trivial:
        return VecOp(x -> evalop(op, x) ./ (fdpow(1 .+ x, a) .* fdpow(1 .- x, b)))
    elseif a != 0
        # (1+x) factor at the left end point:
        return VecOp(x -> evalop(op, x) ./ fdpow(1 .+ x, a))
    elseif b != 0
        # (1-x) factor at the right end point:
        return VecOp(x -> evalop(op, x) ./ fdpow(1 .- x, b))
    end
    return op
end

"""Port of the subfunction `parseDataInputs` of singfun.m (modifies `data`)."""
function singfun_parseDataInputs(data::MStruct, pref)
    if !isfield(data, :exponents) || _isemptyval(data.exponents)
        data.exponents = nothing
    end
    if !isfield(data, :singType) || _isemptyval(data.singType)
        defaultSingType = pref.blowupPrefs.defaultSingType
        data.singType = [defaultSingType, defaultSingType]
    end
    return data
end

"""
    singfun_constructSmoothPart(op, data, pref)

Port of `singfun.constructSmoothPart`: construct the smooth part with
`smoothfun.constructor`.
"""
Base.@nospecializeinfer function singfun_constructSmoothPart(@nospecialize(op), data = nothing, pref = nothing)
    if _sf_isemptyarg(pref)
        pref = chebfunpref()
    end
    return smoothfun_constructor(op, _sf_isemptyarg(data) ? MStruct() : data, pref)
end

"""
    singfun_findSingExponents(op, singType) -> [a, b]

Port of `singfun.findSingExponents`: determine the exponents of the endpoint
singularities of `op` according to `singType` (2-vector of "pole", "sing",
"root" or "none").
"""
Base.@nospecializeinfer function singfun_findSingExponents(@nospecialize(op), singType)
    exponents = zeros(2)
    if isnumeric_op(op)
        return exponents
    end
    singEnd = ("left", "right")
    for k in 1:2
        st = lowercase(String(singType[k]))
        if st == "pole"
            exponents[k] = singfun_findPoleOrder(op, singEnd[k])
        elseif st == "sing" || st == "root"
            exponents[k] = singfun_findSingOrder(op, singEnd[k])
        elseif st == "none"
            exponents[k] = 0
        else
            cheb_error("CHEBFUN:SINGFUN:findSingExponents:unknownPref",
                       "singType \"$(singType[k])\" unknown.")
        end
    end
    return exponents
end

"""
    singfun_findPoleOrder(op, singEnd)

Port of `singfun.findPoleOrder`: the (negative integer) order of a pole of
`op` at the end `singEnd` ("left" or "right").
"""
Base.@nospecializeinfer function singfun_findPoleOrder(@nospecialize(op), singEnd)
    # Distance from the singularity (MATLAB 10.^(-1:-1:-15)'):
    x = [fdpow(10.0, -Float64(k)) for k in 1:15]
    s = lowercase(String(singEnd))
    if s == "right"         # A pole is expected at x = 1
        fvalsRight = evalop(op, 1 .- x)
        poleOrder = _singfun_poleOrderFinder(fvalsRight, x)
    elseif s == "left"      # A pole is expected at x = -1
        fvalsLeft = evalop(op, -1 .+ x)
        poleOrder = _singfun_poleOrderFinder(fvalsLeft, x)
    else
        cheb_error("CHEBFUN:SINGFUN:findPoleOrder:unknownPref",
                   "Blowup preference \"$singEnd\" unknown.")
    end
    # Pole order is negative of the exponent:
    return -Float64(poleOrder)
end

function _singfun_poleOrderFinder(fvals, x)
    # Take the absolute values; discard Infs.
    smoothVals = abs.(fvals[:, 1])
    ind = isinf.(smoothVals)
    smoothVals = smoothVals[.!ind]
    x = x[.!ind]
    if any(isinf, smoothVals)
        cheb_error("CHEBFUN:SINGFUN:findPoleOrder:infEval", "Function returned inf value.")
    end
    if any(isnan, smoothVals)
        cheb_error("CHEBFUN:SINGFUN:findPoleOrder:nanEval", "Function returned NaN value.")
    end
    testRatio = 1.01
    maxPoleOrder = chebfunpref().blowupPrefs.maxPoleOrder
    poleOrder = 0
    # Multiply by x until the values stop increasing toward the endpoint:
    while all(smoothVals[2:end] ./ smoothVals[1:end-1] .> testRatio) &&
          (poleOrder <= maxPoleOrder)
        poleOrder += 1
        smoothVals = smoothVals .* x
    end
    if poleOrder > maxPoleOrder
        cheb_error("CHEBFUN:SINGFUN:findPoleOrder:fail",
                   "Pole order exceeds limit for maximum pole order.")
    end
    return poleOrder
end

"""
    singfun_findSingOrder(op, singEnd)

Port of `singfun.findSingOrder`: the (fractional) order of the singularity
of `op` at the end `singEnd` ("left" or "right").
"""
Base.@nospecializeinfer function singfun_findSingOrder(@nospecialize(op), singEnd)
    # Find an upper bound on the order from the pole order:
    poleBound = -singfun_findPoleOrder(op, singEnd)
    # Distance from the singularity:
    x = eps() .* collect(11.0:-1.0:2.0)
    s = lowercase(String(singEnd))
    if s == "right"         # A pole is expected at x = 1.
        fvalsRight = evalop(op, 1 .- x)
        singOrder = _singfun_singOrderFinder(fvalsRight, x, poleBound)
    elseif s == "left"      # A pole is expected at x = -1.
        fvalsLeft = evalop(op, -1 .+ x)
        singOrder = _singfun_singOrderFinder(fvalsLeft, x, poleBound)
    else
        cheb_error("CHEBFUN:SINGFUN:findSingOrder:unknownPref",
                   "Blowup preference \"$singEnd\" unknown.")
    end
    # Singularity order is negative of the exponent:
    singOrder = -singOrder
    # A root of order >= 1 is left to the smooth part:
    if singOrder >= 1
        singOrder = 0.0
    end
    return singOrder
end

function _singfun_singOrderFinder(fvals, x, poleBound)
    singOrder = poleBound - 1
    n = 11
    exponentGrid = linspace(poleBound - 1, poleBound, n)
    absFvals = abs.(fvals[:, 1])
    nIter = 0
    tol = chebfunpref().blowupPrefs.exponentTol
    maxIter = 100
    _convex(v) = all(Base.diff(Base.diff(v)) .> 0)
    while (abs(exponentGrid[end] - exponentGrid[1]) > tol) && (nIter <= maxIter)
        k = 1
        smoothVals = absFvals .* fdpow.(x, exponentGrid[k])
        # Find the first exponent for which the values are no longer convex:
        while _convex(smoothVals) && (k < n)
            k += 1
            smoothVals = absFvals .* fdpow.(x, exponentGrid[k])
        end
        if (k == n) && _convex(smoothVals)
            singOrder = exponentGrid[n]
            return singOrder
        else
            singOrder = exponentGrid[k]
            if k == 1
                return singOrder
            else
                exponentGrid = linspace(exponentGrid[k-1], exponentGrid[k], n)
                nIter += 1
            end
        end
    end
    return singOrder
end

"""Port of `singfun.make`: constructor shortcut, `make(SingFun, op, data, pref)`."""
make(::Type{SingFun}, args...) = singfun(args...)
make(::SingFun, args...) = singfun(args...)

"""
    singfun_smoothFun2SingFun(f)

Port of `singfun.smoothFun2SingFun`: convert a SMOOTHFUN to a SINGFUN with
zero exponents (SINGFUNs are returned unchanged).
"""
function singfun_smoothFun2SingFun(f)
    f isa SingFun && return f
    if f isa SmoothFun
        g = f
        f = SingFun(nothing, [0.0, 0.0])    # (MATLAB: singfun.zeroSingFun())
        f.smoothPart = g
        return f
    end
    cheb_error("CHEBFUN:SINGFUN:smoothFun2SingFun:unknownType",
               "Unknown type of function passed.")
end

"""Port of `singfun.zeroSingFun`: the zero SINGFUN."""
function singfun_zeroSingFun()
    s = singfun()
    s.smoothPart = singfun_constructSmoothPart(0, nothing, nothing)
    s.exponents = [0.0, 0.0]
    return s
end

"""
    singFun2SmoothFun(f)

Port of @singfun/singFun2SmoothFun.m: the smooth part of `f` if `f` has no
nontrivial exponents, otherwise `f`.
"""
function singFun2SmoothFun(f::SingFun)
    if issmooth(f)
        f = f.smoothPart
    end
    return f
end
singFun2SmoothFun(f::SmoothFun) = f

"""Port of @singfun/issmooth.m: true if `f` has no singular factors."""
issmooth(f::SingFun) = all(f.exponents .== 0) || all(iszero(f.smoothPart))

"""Port of the method isPeriodicTech of singfun.m."""
isPeriodicTech(f::SingFun) = isPeriodicTech(f.smoothPart)
