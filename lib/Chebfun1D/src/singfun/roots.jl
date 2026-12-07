# Roots and extrema of SINGFUNs, restriction and composition.  Ports of
# @singfun/roots.m, minandmax.m, max.m, min.m, restrict.m, compose.m and
# feval.m.

"""
    feval(f::SingFun, x)   /   f(x)

Port of @singfun/feval.m: evaluate `f` at the points `x` (scalar, vector or
matrix).
"""
function feval(f::SingFun, x)
    # Evaluate the smooth part:
    val = feval(f.smoothPart, x)
    # Multiply by the singular factors:
    if f.exponents[1] != 0
        val = val .* fdpow(1 .+ x, f.exponents[1])
    end
    if f.exponents[2] != 0
        val = val .* fdpow(1 .- x, f.exponents[2])
    end
    return val
end
(f::SingFun)(x) = feval(f, x)

"""
    roots(f::SingFun, varargin...)

Port of @singfun/roots.m: roots of the smooth part (options are passed on),
plus -1 / 1 when the corresponding exponent is positive.
"""
function roots(f::SingFun, varargin...; kw...)
    tol = eps()
    if isempty(f)
        return Float64[]
    end
    # Roots of the smooth part:
    out = vec(roots(f.smoothPart, varargin...; kw...))
    anyRoots = !isempty(out)
    # Root at the left endpoint:
    if f.exponents[1] > 0
        if anyRoots
            if abs(1 + out[1]) < tol
                out = copy(out)
                out[1] = -1
            else
                out = [-1; out]
            end
        else
            out = [-1.0]
        end
    end
    # Root at the right endpoint:
    if f.exponents[2] > 0
        if anyRoots
            if abs(1 - out[end]) < tol
                out = copy(out)
                out[end] = 1
            else
                out = [out; 1]
            end
        else
            out = [out; 1]
        end
    end
    return out
end

"""
    vals, pos = minandmax(f::SingFun)

Port of @singfun/minandmax.m: global minimum and maximum of `f` on [-1, 1]
(`vals = [min; max]`, `pos` their locations, 2 x 1 matrices).  A singular
endpoint gives -Inf or Inf.
"""
function minandmax(f::SingFun)
    tol = chebfunpref().blowupPrefs.exponentTol
    exps = f.exponents
    if !any(exps .!= 0) || all(abs.(exps) .< tol)
        # No singularities: minandmax of the smooth part.
        return minandmax(f.smoothPart)
    end

    minF = nothing
    maxF = nothing
    minLoc = nothing
    maxLoc = nothing

    # Singularity at the left end:
    if exps[1] < -tol
        fVal = feval(f, -1.0)
        if fVal == Inf
            maxF = Inf
            maxLoc = -1.0
        elseif fVal == -Inf
            minF = -Inf
            minLoc = -1.0
        else
            cheb_error("CHEBFUN:SINGFUN:minandmax:boundedness",
                       "Function has a singularity but isn't infinite at the left endpoint")
        end
    end

    # Singularity at the right end:
    if exps[2] < -tol
        fVal = feval(f, 1.0)
        if fVal == Inf
            maxF = Inf
            maxLoc = 1.0
        elseif fVal == -Inf
            minF = -Inf
            minLoc = 1.0
        else
            cheb_error("CHEBFUN:SINGFUN:minandmax:boundedness",
                       "Function has a singularity but isn't infinite at the right endpoint")
        end
    end

    # The remaining extrema are at the critical points or the endpoints:
    if minF === nothing || maxF === nothing
        fp = diff(f)
        r = roots(fp)
        r = munique([-1.0; vec(r); 1.0])
        fr = feval(f, r)
        if maxF === nothing
            maxF, maxIndex = mfindmax(fr)
            maxLoc = r[maxIndex]
        end
        if minF === nothing
            minF, minIndex = mfindmin(fr)
            minLoc = r[minIndex]
        end
    end

    vals = reshape([minF; maxF], 2, 1)
    pos = reshape([minLoc; maxLoc], 2, 1)
    return vals, pos
end

# Row i of a (2 x m) result of minandmax; a scalar for one column.
function _sf_minmaxrow(v, i)
    if v isa AbstractMatrix
        return size(v, 2) == 1 ? v[i, 1] : v[i:i, :]
    end
    return v[i]
end

"""
    maxVal, maxPos = findmax(f::SingFun)   (MATLAB `[maxVal, maxPos] = max(f)`)

Port of @singfun/max.m.  `maximum(f)` returns the value only.
"""
function findmax(f::SingFun)
    vals, pos = minandmax(f)
    return _sf_minmaxrow(vals, 2), _sf_minmaxrow(pos, 2)
end
maximum(f::SingFun) = findmax(f)[1]

"""
    minVal, minPos = findmin(f::SingFun)   (MATLAB `[minVal, minPos] = min(f)`)

Port of @singfun/min.m.  `minimum(f)` returns the value only.
"""
function findmin(f::SingFun)
    vals, pos = minandmax(f)
    return _sf_minmaxrow(vals, 1), _sf_minmaxrow(pos, 1)
end
minimum(f::SingFun) = findmin(f)[1]

"""
    restrict(f::SingFun, s)

Port of @singfun/restrict.m: restrict `f` to the subinterval [s[1], s[end]]
of [-1, 1], rescaled to [-1, 1].  For more than two breakpoints a vector of
ONEFUNs (MATLAB cell array) is returned.  Pieces touching a singular endpoint
are SINGFUNs; interior pieces are SMOOTHFUNs.
"""
function restrict(f::SingFun, s)
    if isempty(f)
        return f
    end
    s = Float64.(vec(collect(s)))
    # Check if s is actually a subinterval:
    if (s[1] < -1) || (s[end] > 1) || any(Base.diff(s) .<= 0)
        cheb_error("CHEBFUN:SINGFUN:restrict:badInterval", "Not a valid interval.")
    elseif (length(s) == 2) && all(s .== [-1, 1])
        # Nothing to do here!
        return f
    end

    numInts = length(s) - 1
    g = Vector{OneFun}(undef, numInts)
    e1 = f.exponents[1]
    e2 = f.exponents[2]
    for j in 1:numInts
        # Left end of the restricted interval is -1 and f is singular there:
        if (s[j] == -1) && (e1 != 0)
            gtmp = singfun()
            gtmp.exponents = [e1, 0.0]
            s2 = s[2]
            if e2 == 0
                gtmp.smoothPart = fdpow((1 + s2) / 2, e1) * restrict(f.smoothPart, s[1:2])
            else
                gtmp.smoothPart = times(fdpow((1 + s2) / 2, e1) * restrict(f.smoothPart, s[1:2]),
                    smoothfun_constructor(x -> fdpow(1 - s2 * (x + 1) / 2 - (x - 1) / 2, e2)))
            end
            g[1] = gtmp
            continue
        end
        # Right end of the restricted interval is 1 and f is singular there:
        if (s[j+1] == 1) && (e2 != 0)
            gtmp = singfun()
            gtmp.exponents = [0.0, e2]
            sm = s[end-1]
            if e1 == 0
                gtmp.smoothPart = fdpow((1 - sm) / 2, e2) * restrict(f.smoothPart, s[end-1:end])
            else
                gtmp.smoothPart = times(fdpow((1 - sm) / 2, e2) * restrict(f.smoothPart, s[end-1:end]),
                    smoothfun_constructor(x -> fdpow(sm * (1 - x) / 2 + (x + 1) / 2 + 1, e1)))
            end
            g[end] = gtmp
            continue
        end
        # Interior piece: construct a SMOOTHFUN of f on the subinterval.
        sj = s[j]
        sj1 = s[j+1]
        op = VecOp(x -> feval(f, ((1 .- x) .* sj .+ (1 .+ x) .* sj1) ./ 2))
        data = MStruct(vscale = nothing, hscale = 1)
        g[j] = smoothfun_constructor(op, data)
    end
    if numInts == 1
        return g[1]
    end
    return g
end

"""
    compose(f::SingFun, op, g=nothing, data=MStruct(), pref=nothing)

Port of @singfun/compose.m: SINGFUN of `op(f)` (or `op(f, g)`), with the
exponents detected (or given in `data`); returns a SMOOTHFUN if smooth.
`op` may be a function or a ONEFUN.
"""
function _singfun_compose(f, op, g = nothing, data = nothing, pref = nothing)
    pref = pref === nothing ? chebfunpref() : chebfunpref(pref)
    data = data === nothing ? MStruct() : data
    nfuns = (g === nothing || (g isa AbstractArray && isempty(g))) ? 1 : 2

    # Check the dimensions:
    if nfuns == 2
        if size(f, 2) != size(g, 2)
            cheb_error("CHEBFUN:SINGFUN:compose:dim", "Matrix dimensions must agree.")
        end
    elseif op isa SmoothFun || op isa SingFun
        if (size(op, 2) > 1) && (size(f, 2) > 1)
            cheb_error("CHEBFUN:SINGFUN:compose:arrval",
                       "Cannot compose two array-valued ONEFUN objects.")
        end
    end

    # Construct the composed operator:
    if nfuns == 1
        newop = VecOp(x -> _sf_applyop(op, feval(f, x)))
    else
        newop = VecOp(x -> _sf_applyop(op, feval(f, x), feval(g, x)))
    end

    # Call the SINGFUN constructor:
    h = singfun(newop, data, pref)
    h = simplify(h)
    return singFun2SmoothFun(h)
end
_sf_applyop(op::OneFun, V) = feval(op, narrowreal(V))
_sf_applyop(op, V) = applyelem(op, narrowreal(V))
_sf_applyop(op, V, W) = applyelem(op, narrowreal(V), narrowreal(W))

compose(f::SingFun, op, g = nothing, data = nothing, pref = nothing) =
    _singfun_compose(f, op, g, data, pref)
# (SINGFUN is superior to the SMOOTHFUNs: compose(smoothfun, singfun) and
# compose(smoothfun, op, singfun) are handled by this method too.)
for T in (:ChebTech, :ChebTech1, :ChebTech2, :TrigTech)
    @eval compose(f::$T, op::SingFun, g = nothing, data = nothing, pref = nothing) =
        _singfun_compose(f, op, g, data, pref)
    @eval compose(f::$T, op, g::SingFun, data = nothing, pref = nothing) =
        _singfun_compose(f, op, g, data, pref)
    @eval compose(f::$T, op::SingFun, g::SingFun, data = nothing, pref = nothing) =
        _singfun_compose(f, op, g, data, pref)
end
