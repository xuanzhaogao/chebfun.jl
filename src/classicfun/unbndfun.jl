# Port of @unbndfun: functions on unbounded intervals [-Inf, Inf],
# [-Inf, b] and [a, Inf].

# ---------------------------------------------------------- constructor -----
"""
    unbndfun(op, data=MStruct(), pref=chebfunpref())

MATLAB constructor `unbndfun(op, data, pref)`.  `data.domain` must be
unbounded.  If `data.exponents` is given, the exponents at infinite
endpoints are negated (they describe the growth/decay rate at infinity) and
blowup is turned on; otherwise blowup is turned on if `op` is infinite at an
infinite endpoint.  `unbndfun()` is empty.
"""
function unbndfun(op = nothing, data = nothing, pref = nothing)
    # Construct an empty unbndfun:
    if _cf_isemptyop(op)
        return UnbndFun(Float64[], nothing, nothing)
    end

    # Obtain preferences and data:
    data = _cf_isemptydata(data) ? MStruct() : copy(data)
    pref = pref === nothing ? chebfunpref() : chebfunpref(pref)
    data = _unbndfun_parseDataInputs(data, pref)

    # Check the domain input.
    dom = data.domain
    if length(dom) != 2 || !(dom[2] - dom[1] > 0)
        cheb_error("CHEBFUN:UNBNDFUN:unbndfun:domain",
                   "Domain argument should be a row vector with two entries in increasing order.")
    elseif !any(isinf, dom)
        cheb_error("CHEBFUN:UNBNDFUN:unbndfun:boundedDomain",
                   "Domain argument should be unbounded.")
    end

    # Define the map from [-1, 1] to the unbounded domain:
    unbndmap = createMap(UnbndFun, dom)

    # Remap the OP to be a function on [-1, 1].
    if op isa Function
        op = opcompose(op, unbndmap.For)
    elseif isnumeric_op(op)
        if !_cf_anynz(vec(collect(op)))
            m = size(op, 2)
            op = VecOp(x -> zeros(length(x), m))
        else
            cheb_error("CHEBFUN:UNBNDFUN:unbndfun:inputValues",
                       "UNBNDFUN does not support non-zero construction from values.")
        end
    end

    # Deal with the exponents:
    if _isemptyval(data.exponents)
        # Detect blowup at the endpoints:
        lVal = _cf_evalcol(op, -1.0)
        rVal = _cf_evalcol(op, 1.0)
        if any(isinf, lVal) || any(isinf, rVal)
            pref.blowup = true
            singType = pref.blowupPrefs.defaultSingType
            data.singType = [singType, singType]
        end
    else
        # Negate the exponents at the infinite endpoints:
        ind = isinf.(dom)
        pref.blowup = true
        exps = Float64.(vec(collect(data.exponents)))
        exps[ind] = -exps[ind]
        data.exponents = exps
    end

    # Call the ONEFUN constructor:
    onefun = onefun_constructor(op, data, pref)

    # Add fields:
    return UnbndFun(dom, unbndmap, onefun)
end

# Parse the DATA input to the UNBNDFUN constructor.
function _unbndfun_parseDataInputs(data, pref)
    if !isfield(data, :domain) || _isemptyval(data.domain)
        data.domain = pref.domain
    end
    data.domain = Float64.(vec(collect(data.domain)))
    if !isfield(data, :hscale) || _isemptyval(data.hscale)
        data.hscale = 1.0
    end
    if !isfield(data, :exponents) || _isemptyval(data.exponents)
        data.exponents = nothing
    end
    if !isfield(data, :singType) || _isemptyval(data.singType)
        data.singType = nothing
    end
    return data
end

"""Port of unbndfun.make: `make(UnbndFun, args...) = unbndfun(args...)`."""
make(::Type{UnbndFun}, args...) = unbndfun(args...)

"""Port of unbndfun.createMap: the map from [-1,1] to the unbounded `ends`."""
createMap(::Type{UnbndFun}, ends) = mapping_unbounded(ends)

# ------------------------------------------------------------- methods ------
"""Port of @unbndfun/changeMap.m: map `f` to the unbounded domain `newDom`."""
function changeMap(f::UnbndFun, newDom)
    f = copy(f)
    f.mapping = createMap(UnbndFun, newDom)
    f.domain = newDom
    return f
end

"""
    compose(f::UnbndFun, op)          # OP(F), or G(F) if op is an UnbndFun
    compose(f::UnbndFun, op, g, data=MStruct(), pref=chebfunpref())

Port of @unbndfun/compose.m.
"""
function compose(f::UnbndFun, op)
    f = copy(f)
    if op isa UnbndFun
        # Composition of two UNBNDFUN objects ( out = g(f) ):
        g = op
        fMapped = g.mapping.Inv(f.onefun)
        f.onefun = compose(fMapped, g.onefun)
    else
        # Standard composition ( out = OP(F) ):
        f.onefun = compose(f.onefun, op)
    end
    return f
end
function compose(f::UnbndFun, op, g, data = nothing, pref = nothing)
    # out = OP(F, G):
    pref = pref === nothing ? chebfunpref() : chebfunpref(pref)
    if _cf_isemptydata(data)
        data = MStruct()
    end
    f = copy(f)
    if g === nothing || (g isa AbstractArray && isempty(g))
        f.onefun = compose(f.onefun, op, nothing, data, pref)
    else
        f.onefun = compose(f.onefun, op, g.onefun, data, pref)
    end
    return f
end

"""
    cumsum(f::UnbndFun, dim=1)

Port of @unbndfun/cumsum.m: indefinite integral of `f` (`dim = 1`) or the
cumulative sum over the columns (`dim = 2`).
"""
function cumsum(f::UnbndFun, dim::Integer = 1)
    # Trivial case:
    if isempty(f)
        return f
    end
    if dim == 1
        return _unbndfun_cumsumCtsDim(f)
    elseif dim == 2
        f = copy(f)
        f.onefun = cumsum(f.onefun, 2)
        return f
    end
    cheb_error("CHEBFUN:UNBNDFUN:cumsum:input", "The third argument is unrecognizable.")
end

# Indefinite integral along the continuous dimension.
function _unbndfun_cumsumCtsDim(f::UnbndFun)
    g = copy(f)

    # Rescaling factor is the derivative of the forward map:
    pref = MStruct(blowup = true)
    Der = g.mapping.Der
    rescaleFactor = onefun_constructor(VecOp(x -> Der(x)), nothing, pref)
    exps = get(rescaleFactor, :exponents)

    # Try to see if we can extract boundary roots:
    numRoots = -repeat(reshape(Float64.(collect(exps)), 2, 1), 1, size(g, 2))
    h, rootsLeft, rootsRight = extractBoundaryRoots(g.onefun, numRoots)

    # Check to see if we can cancel the singularities in the rescaleFactor:
    if all(vec(rootsLeft) .== numRoots[1, :]) && all(vec(rootsRight) .== numRoots[2, :])
        g.onefun = cumsum(times(h, rescaleFactor.smoothPart))
    else
        g.onefun = cumsum(times(g.onefun, rescaleFactor))
    end
    return g
end

"""
    diff(f::UnbndFun, k=1, dim=1)

Port of @unbndfun/diff.m: `k`-th derivative of `f` (chain rule with the
derivative of the inverse map), or `k`-th difference across columns
(`dim = 2`).
"""
function diff(f::UnbndFun, k = 1, dim::Integer = 1)
    if k === nothing || (k isa AbstractArray && isempty(k))
        k = 1
    end
    isempty(f) && return f
    if dim == 2
        f = copy(f)
        f.onefun = diff(f.onefun, k, 2)
        return f
    end
    # Compute the derivative of the inverse map:
    Der = f.mapping.Der
    invDer = copy(f)
    invDer.onefun = onefun_constructor(VecOp(x -> 1 ./ Der(x)))
    for j in 1:k
        f = copy(f)
        f.onefun = diff(f.onefun)
        f = times(f, invDer)
    end
    return f
end

"""Port of @unbndfun/feval.m: evaluate `f` at `x` (including +-Inf)."""
function feval(f::UnbndFun, x, args...)
    x = _cf_arr(x)
    if x isa Number
        z = isinf(x) ? float(sign(x)) : f.mapping.Inv(x)
    else
        z = f.mapping.Inv(x)
        mask = isinf.(x)
        if any(mask)
            z = copy(z)
            z[mask] = sign.(x[mask])
        end
    end
    return feval(f.onefun, z)
end

"""Port of @unbndfun/flipud.m: not supported."""
flipud(f::UnbndFun) = cheb_error("CHEBFUN:UNBNDFUN:flipud:noSupport",
                                 "FLIPUD does not support UNBNDFUN objects.")

"""Port of @unbndfun/fracInt.m: not supported."""
fracInt(f::UnbndFun, mu) =
    cheb_error("CHEBFUN:UNBNDFUN:fracInt:noSupport",
               "Fractional integrals on unbounded domains are not yet supported.")

"""
    innerProduct(f::UnbndFun, g::UnbndFun)

Port of @unbndfun/innerProduct.m: `sum(conj(f) .* g)`.
"""
function innerProduct(f::UnbndFun, g::UnbndFun)
    if isempty(f) || isempty(g)
        return Float64[]
    end
    integrand = times(conj(f), g)
    return sum(integrand)
end
function innerProduct(f::UnbndFun, g::_CFNum)
    isempty(f) || isempty(g) ? Float64[] :
    cheb_error("CHEBFUN:UNBNDFUN:innerProduct:input",
               "innerProduct() only operates on two UNBNDFUN objects.")
end
function innerProduct(f::_CFNum, g::UnbndFun)
    isempty(f) || isempty(g) ? Float64[] :
    cheb_error("CHEBFUN:UNBNDFUN:innerProduct:input",
               "innerProduct() only operates on two UNBNDFUN objects.")
end

"""Port of @unbndfun/mldivide.m: `A.onefun \\ B.onefun`."""
mldivide(A::UnbndFun, B::UnbndFun) = A.onefun \ B.onefun
Base.:\(A::UnbndFun, B::UnbndFun) = mldivide(A, B)

"""Port of @unbndfun/mrdivide.m: UNBNDFUN / double."""
function mrdivide(A::UnbndFun, B::_CFNum)
    if (size(B, 2) != size(A, 2)) && !(_cf_isdouble(B) && length(B) == 1)
        cheb_error("CHEBFUN:UNBNDFUN:mrdivide:size", "Matrix dimensions must agree.")
    elseif _cf_isdouble(B)    # UNBNDFUN / double
        X = copy(A)
        if length(B) == 1
            X.onefun = X.onefun / _cf_float(B)    # mrdivide of the onefun
        else
            X.onefun = A.onefun / _cf_float(B)
        end
        return X
    end
    cheb_error("CHEBFUN:UNBNDFUN:mrdivide:badArg",
               "unbndfun/$(_cf_mclass(B)) is not well-defined.")
end
function mrdivide(A::_CFNum, B::UnbndFun)
    if size(B, 2) != size(A, 2)
        cheb_error("CHEBFUN:UNBNDFUN:mrdivide:size", "Matrix dimensions must agree.")
    elseif _cf_isdouble(A)
        cheb_error("CHEBFUN:UNBNDFUN:mrdivide:doubleDivUnbndfun",
                   "/ does not support the division of a numerical matrix divided by by an UNBNDFUN.")
    end
    cheb_error("CHEBFUN:UNBNDFUN:mrdivide:badArg",
               "$(_cf_mclass(A))/unbndfun is not well-defined.")
end
function mrdivide(A::UnbndFun, B::UnbndFun)
    if size(B, 2) != size(A, 2)
        cheb_error("CHEBFUN:UNBNDFUN:mrdivide:size", "Matrix dimensions must agree.")
    end
    cheb_error("CHEBFUN:UNBNDFUN:mrdivide:unbndfunDivUnbndfun",
               "Use ./ to divide UNBNDFUN by an UNBNDFUN.")
end
Base.:/(A::UnbndFun, B::_CFNum) = mrdivide(A, B)
Base.:/(A::_CFNum, B::UnbndFun) = mrdivide(A, B)
Base.:/(A::UnbndFun, B::UnbndFun) = mrdivide(A, B)

"""
    plotData(f::UnbndFun, g=nothing, h=nothing)

Port of @unbndfun/plotData.m: data (an MStruct) for plotting `f` (or `f`
against `g`, or a 3D plot of `f`, `g`, `h`).
"""
function plotData(f::UnbndFun, g = nothing, h = nothing)
    if g === nothing || (g isa AbstractArray && isempty(g))
        # PLOT(F):
        data = plotData(f.onefun)

        # Map the 'x' data using the UNBNDFUN map:
        data.xLine = f.mapping.For(data.xLine)
        data.xPoints = f.mapping.For(data.xPoints)
        data.xLim = f.mapping.For(Float64.(collect(data.xLim)))

        # Choose a window size:
        xLimWindow = Float64.(collect(get(f, :domain)))
        windowSize = 10
        if all(isinf, xLimWindow)
            center = 0
            if isinf(xLimWindow[1])
                xLimWindow[1] = center - windowSize
            end
            if isinf(xLimWindow[2])
                xLimWindow[2] = center + windowSize
            end
        elseif isinf(xLimWindow[1])
            xLimWindow[1] = xLimWindow[2] - windowSize
        else
            xLimWindow[2] = xLimWindow[1] + windowSize
        end

        # Set the y limits based on the values inside the window:
        mask = (data.xLine .> data.xLim[1]) .& (data.xLine .< data.xLim[2])
        # (As in MATLAB, the logical mask selects from the first column.)
        yLine = floatmat(data.yLine)
        ym = yLine[:, 1][vec(mask)]
        data.yLim = [mmin(ym), mmax(ym)]

        # Set the x limits:
        xLim = copy(data.xLim)
        if isfinite(xLim[1])
            xLim[1] = (xLim[1] + xLimWindow[1]) / 2
        else
            xLim[1] = mmax([xLim[1], xLimWindow[1]])
        end
        if isfinite(xLim[2])
            xLim[2] = (xLim[2] + xLimWindow[2]) / 2
        else
            xLim[2] = mmin([xLim[2], xLimWindow[2]])
        end
        data.xLim = xLim

        # Get the jump data:
        data.xJumps = [f.domain[1]; NaN; f.domain[2]]
        data.yJumps = _classicfun_getJumps(f, data.yLine)
        data.defaultXLim = 0
    elseif h === nothing || (h isa AbstractArray && isempty(h))
        # PLOT(F, G):
        data = plotData(f.onefun, g.onefun)
        data.xJumps = _classicfun_getJumps(f, data.xLine)
        data.yJumps = _classicfun_getJumps(g, data.yLine)
    else
        # PLOT3(F, G, H):
        data = plotData(f.onefun, g.onefun, h.onefun)
        data.xJumps = _classicfun_getJumps(f, data.xLine)
        data.yJumps = _classicfun_getJumps(g, data.yLine)
        data.zJumps = _classicfun_getJumps(h, data.zLine)
    end
    return data
end

"""Port of @unbndfun/poly.m: not supported."""
poly(f::UnbndFun) = cheb_error("CHEBFUN:UNBNDFUN:poly:noSupport",
                               "POLY does not support UNBNDFUN objects.")

"""Port of @unbndfun/qr.m: not supported."""
qr(f::UnbndFun, args...; nargout::Int = 1) =
    cheb_error("CHEBFUN:UNBNDFUN:qr:qr", "QR decomposition for UNBNDFUN is not supported.")

"""
    restrict(f::UnbndFun, s)

Port of @unbndfun/restrict.m: restrict `f` to the subinterval(s) given by
`s`; the pieces are reconstructed (BNDFUNs on bounded pieces, UNBNDFUNs on
unbounded ones).  Returns a vector of FUNs if `s` has more than two entries.
"""
function restrict(f::UnbndFun, s)
    # Check if subint is actually a subinterval:
    if isempty(f)
        return f
    end
    s = Float64.(vec(collect(s)))
    if s[1] < f.domain[1] || s[end] > f.domain[2] || any(Base.diff(s) .<= 0)
        cheb_error("CHEBFUN:UNBNDFUN:restrict:badInterval", "Not a valid interval.")
    elseif length(s) == 2 && all(s .== f.domain)
        # Nothing to do here!
        return f
    end

    numSubDom = length(s) - 1

    # Exponents at the new boundaries:
    exps = nothing
    if issing(f)
        exps = Float64.(collect(get(f, :exponents)))
        if _cf_anynz(exps)
            interiorExps = zeros(numSubDom - 1)
            exps = [exps[1]; interiorExps; exps[2]]
            if s[1] == -Inf
                exps[1] = -exps[1]
            elseif f.domain[1] == -Inf
                exps[1] = 0
            end
            if s[end] == Inf
                exps[end] = -exps[end]
            elseif f.domain[end] == Inf
                exps[end] = 0
            end
        end
    end

    vs = get(f, :vscale)
    g = Vector{Any}(undef, numSubDom)
    data = MStruct()
    for k in 1:numSubDom
        pref = chebfunpref()
        if exps !== nothing && _cf_anynz(exps[k:k+1])
            data.exponents = exps[k:k+1]
            if k == 1 || k == numSubDom
                pref.techPrefs.extrapolate = true
            end
        else
            data.exponents = nothing
        end
        data.domain = s[k:k+1]
        data.vscale = vs
        g[k] = classicfun_constructor(VecOp(x -> feval_mat(f, x)), data, pref)
    end

    if numSubDom == 1
        return g[1]
    end
    return [x for x in g]
end

"""
    roots(f::UnbndFun, args...)

Port of @unbndfun/roots.m: as for CLASSICFUN, but spurious roots at
infinity (where `f` decays to zero) are filtered out.
"""
function roots(f::UnbndFun, args...)
    if length(args) >= 1 && args[1] isa MStruct
        opts = copy(args[1])
        opts.filter = _unbndfun_unbndFilter
        return _classicfun_roots(f, opts, args[2:end]...)
    end
    return _classicfun_roots(f, args..., "filter", _unbndfun_unbndFilter)
end

# Filter out roots at infinity: R are the roots of the ONEFUN F on [-1, 1].
function _unbndfun_unbndFilter(r, f)
    r = collect(r)
    numRoots = length(r)
    mask = falses(numRoots)
    tol = 10 * eps() * mmax(get(f, :vscale))
    n = max(numRoots, 20)
    if abs(_cf_scalar(feval(f, -1.0))) < tol
        for k in 1:numRoots
            if r[k] > 0
                continue
            end
            testGrid = linspace(-1, r[k], n)
            if mnorm(vec(feval(f, testGrid)), Inf) < tol
                mask[k] = true
            else
                break
            end
        end
    end
    if abs(_cf_scalar(feval(f, 1.0))) < tol
        for k in numRoots:-1:1
            if r[k] < 0
                continue
            end
            testGrid = linspace(r[k], 1, n)
            if mnorm(vec(feval(f, testGrid)), Inf) < tol
                mask[k] = true
            else
                break
            end
        end
    end
    return r[.!mask]
end
_cf_scalar(x::Number) = x
_cf_scalar(x::AbstractArray) = x[1]

"""
    sum(f::UnbndFun)

Port of @unbndfun/sum.m: definite integral of `f` over its unbounded domain
(a 1 x m row; +-Inf or NaN for functions that do not decay).
"""
function sum(g::UnbndFun)
    dom = g.domain

    # Get the exponents:
    if g.onefun isa SingFun
        exponents = Float64.(collect(g.onefun.exponents))
    else
        exponents = nothing
    end

    # Cancel the negative exponents if the smooth part has boundary roots:
    g = copy(g)
    g.onefun = cancelExponents(g.onefun)

    # Get the function values at the end points:
    vends = [rowmat(get(g, :lval)); rowmat(get(g, :rval))]
    tol = eps() .* rowmat(get(g, :vscale))
    m = size(g, 2)
    unbounded = zeros(2, m)

    # Get the mask for the infinite values:
    maskLeft = vec(abs.(vends[1:1, :]) .> 1e5 .* tol)
    maskRight = vec(abs.(vends[2:2, :]) .> 1e5 .* tol)

    # Set the unbounded values:
    if isinf(dom[1]) && any(maskLeft)
        unbounded[1, maskLeft] = sign.(vends[1, maskLeft]) .* Inf
    end
    if isinf(dom[2]) && any(maskRight)
        unbounded[2, maskRight] = sign.(vends[2, maskRight]) .* Inf
    end

    if any(!iszero, unbounded)
        out = msum(unbounded)
    else
        out = nothing
    end

    # Return if the function does not decay at the infinite endpoint(s):
    if out !== nothing && (all(isinf, out) || all(isnan, out))
        return out
    end
    tmp_out = out

    # Warn the user if the function decays slowly:
    decayMask = (isdecay(g.onefun) .== 0) .& isinf.(repeat(reshape(dom, 2, 1), 1, m)) .&
                (unbounded .== 0)
    if mtrue(many(decayMask))
        cheb_warn("CHEBFUN:UNBNDFUN:sum:slowDecay",
                  "Result may not be accurate as the function decays slowly at infinity.")
    end

    # Construct the integrand on [-1, 1] and integrate:
    integrandOp = VecOp(x -> _unbndfun_integrand(x, g))
    if exponents === nothing
        tech = get(g.onefun, :tech)
        if tech <: ChebTech
            techPrefs = MStruct(fixedLength = length(g))
        else
            techPrefs = nothing
        end
        integrand = make(tech, integrandOp, nothing, techPrefs)
    else
        newExponents = mod.(exponents .- 2 .* isinf.(dom), 1)
        data = MStruct(exponents = newExponents)
        integrand = singfun(integrandOp, data, nothing)
    end
    out = sum(integrand)

    # Replace the infinite values:
    if tmp_out !== nothing
        mask = isinf.(tmp_out)
        if any(mask)
            out = out isa Number ? tmp_out : copy(out)
            out isa Number || (out[mask] = tmp_out[mask])
        end
    end
    return out
end

# The integrand for sum: f(map(x)) * map'(x), with tiny values set to zero.
function _unbndfun_integrand(x, g)
    tol = 10 * eps() .* rowmat(get(g, :vscale))
    y = feval_mat(g, g.mapping.For(x))
    y = copy(y)
    y[abs.(y) .< repeat(tol, size(y, 1), 1)] .= 0
    y = y .* repeat(g.mapping.Der(x), 1, size(y, 2))
    return y
end
