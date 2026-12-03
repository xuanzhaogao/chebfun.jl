# Port of the abstract classes @onefun (constructor, lval, rval) and
# @smoothfun (constructor, isPeriodicTech, funqui).

"""
    onefun_constructor(op, data=MStruct(), pref=chebfunpref())

Port of `onefun.constructor`: returns `op` if it is already a ONEFUN; a
SINGFUN (or its smooth part, if it turns out to be smooth) if blowup is on or
nonzero exponents are given; otherwise `smoothfun_constructor(op, data, pref)`.
"""
function onefun_constructor(op = nothing, data = nothing, pref = nothing)
    if _cf_isemptydata(data)
        data = MStruct()
    end
    pref = pref === nothing ? chebfunpref() : chebfunpref(pref)

    if op isa OneFun
        # OP is already a ONEFUN!
        return op
    elseif mtrue(pref.blowup) || (isfield(data, :exponents) && _cf_anynz(data.exponents))
        # Blowup mode or the exponents are given.
        obj = singfun(op, data, pref)
        # Return just a SMOOTHFUN if no singularities found:
        if issmooth(obj)
            obj = obj.smoothPart
        end
        return obj
    end
    # STANDARD mode; create a SMOOTHFUN.
    return smoothfun_constructor(op, data, pref)
end

"""Port of @onefun/lval.m: value at the left endpoint, `feval(f, -1)`."""
lval(f::OneFun) = feval(f, -1)

"""Port of @onefun/rval.m: value at the right endpoint, `feval(f, 1)`."""
rval(f::OneFun) = feval(f, 1)

# ------------------------------------------------------------- smoothfun ----
"""
    smoothfun_constructor(op, data=MStruct(), pref=chebfunpref())

Port of `smoothfun.constructor`: calls the constructor of `pref.tech` with the
tech preferences of `pref` (MATLAB `feval(pref.tech, op, data,
pref.techPrefs)`).  With `pref.enableFunqui` the values `op` are first turned
into an equispaced-data interpolant by `funqui`.
"""
function smoothfun_constructor(op = nothing, data = nothing, pref = nothing)
    if _cf_isemptydata(data)
        data = MStruct()
    end
    pref = pref === nothing ? chebfunpref() : chebfunpref(pref)

    if mtrue(pref.enableFunqui)
        op = funqui(op)
    end

    # The technology is chosen by a runtime preference. Dispatch once here
    # instead of inferring every matching make method and its constructors.
    return Base.inferencebarrier(make)(pref.tech, op, data, MStruct(pref.techPrefs))
end

"""Port of smoothfun/isPeriodicTech (false for non-periodic techs)."""
isPeriodicTech(f::SmoothFun) = false

"""
    funqui(vals)

Port of the subfunction `funqui` of @smoothfun/smoothfun.m: return a
(vectorised) function handle that evaluates the Floater--Hormann rational
interpolant through the equispaced data `vals` on [-1, 1].
"""
function funqui(vals)
    vals = floatmat(vals)
    n = size(vals, 1) - 1

    if n < 60
        maxd = min(n, 35)
    elseif n < 100
        maxd = 30
    elseif n < 1000
        maxd = 25
    elseif n < 5000
        maxd = 20
    else
        maxd = 15
    end

    # (MATLAB grows ERRS as needed; it is always filled consecutively.)
    errs = Float64[]
    x = linspace(-1, 1, n + 1)
    xrm = copy(x)
    if n > 2
        rmIndex = [2, n - 1]
    else
        rmIndex = Int[]
    end
    deleteat!(xrm, unique(rmIndex))

    linComb = sin.(Float64.(1:size(vals, 2)))
    fvals = vals * linComb
    fvalsrm = copy(fvals)
    deleteat!(fvalsrm, unique(rmIndex))

    if mnorm(fvals[rmIndex], Inf) < 2 * eps() * mnorm(fvals, Inf)
        dOpt = min(4, n)
    else
        for d in 0:min(n - 2, maxd)
            if d <= (n - 5) / 2
                wl = abs.(_smoothfun_fhBaryWts(xrm, d, d + 2))
                wr = flipud(abs.(_smoothfun_fhBaryWts(flipud(xrm), d, d + 2)))
                w = [wl; wl[end] .* ones(max(n - 5 - 2 * d, 0)); wr]
                w[1:2:end] = -w[1:2:end]
            else
                w = _smoothfun_fhBaryWts(xrm, d)
            end
            yyrm = bary(x[rmIndex], fvalsrm, xrm, w)
            push!(errs, mmax(vec(abs.(yyrm .- fvals[rmIndex]))))
            if errs[d+1] > 1000 * minimum(errs[1:d+1])
                break
            end
        end
        _, minInd = mfindmin(errs)
        dOpt = minInd - 1
    end

    if dOpt <= (n + 1) / 2
        wl = abs.(_smoothfun_fhBaryWts(x, dOpt, dOpt + 1))
        wm = fill(wl[end], max(n - 1 - 2 * dOpt, 0))
        w = [wl; wm]
        w = w[1:ceil(Int, (n + 1) / 2)]
        if mod(n, 2) == 1
            w = [w; flipud(w)]
        else
            w = [w[1:end-1]; flipud(w)]
        end
        w[1:2:end] = -w[1:2:end]
    else
        w = _smoothfun_fhBaryWts(x, dOpt)
    end

    return VecOp(zz -> bary(zz, vals, x, w))
end

# Barycentric weights of the Floater--Hormann interpolant of degree D on the
# nodes X (only the first MAXIND weights are computed).
function _smoothfun_fhBaryWts(x, d, maxind = nothing)
    n = length(x) - 1
    if maxind === nothing
        maxind = n + 1
    end
    numWeights = min(n + 1, maxind)
    w = zeros(numWeights)
    for k in 0:(numWeights-1)
        for i in max(0, k - d):min(k, n - d)
            s = 1.0
            for j in i:min(n, i + d)
                if j != k
                    s = s / (x[k+1] - x[j+1])
                end
            end
            w[k+1] = w[k+1] + (-1)^i * s
        end
    end
    return w
end
