# Core of the @chebtech abstract class: construction, happiness, evaluation.
# (Ported from @chebtech/{chebtech,populate,happinessCheck,standardCheck,
#  sampleTest,extrapolate,prolong,vscale,feval,clenshaw,techPref,
#  parseDataInputs}.m)

isnumeric_op(op) = op isa Number || op isa AbstractArray{<:Number}

"""Default chebtech preferences (port of `chebtech.techPref`)."""
function techPref(::Type{<:ChebTech})
    return MStruct(chebfuneps = 2.0^-52,
                   minSamples = 17,
                   maxLength = 2^16 + 1,
                   fixedLength = NaN,
                   extrapolate = false,
                   sampleTest = true,
                   refinementFunction = "nested",
                   happinessCheck = "standard",
                   useTurbo = false)
end
techPref(f::ChebTech, args...) = techPref(typeof(f), args...)
techPref(T::Type{<:ChebTech}, ::Nothing) = techPref(T)

"""Port of `chebtech.parseDataInputs` (returns a copy)."""
function chebtech_parseDataInputs(data, pref)
    data = data === nothing ? MStruct() : copy(data)
    if !isfield(data, :vscale) || _isemptyval(data.vscale)
        data.vscale = 0.0
    end
    if !isfield(data, :hscale) || _isemptyval(data.hscale)
        data.hscale = 1.0
    end
    return data
end
_isemptyval(v) = v === nothing || (v isa AbstractArray && isempty(v)) ||
                 (v isa AbstractString && isempty(v))

# Generic construction shared by ChebTech1 / ChebTech2 (the class constructor
# in @chebtech1/chebtech1.m and @chebtech2/chebtech2.m).
function _chebtech_construct(T::Type{<:ChebTech}, op, data, pref)
    if op === nothing || (op isa AbstractArray && isempty(op))
        return T()
    end
    data = data === nothing ? MStruct() : data
    pref = pref === nothing ? techPref(T) : techPref(T, pref)
    data = chebtech_parseDataInputs(data, pref)

    # Force a fixed length if requested:
    if !(isnumeric_op(op) || op isa ValsCoeffs) && !isnan(pref.fixedLength) && !pref.useTurbo
        op = evalop(op, chebpts(T, Int(pref.fixedLength)))
    end

    obj, values = populate(T(), op, data, pref)

    if isnumeric_op(op) || op isa ValsCoeffs
        if !isnan(pref.fixedLength)
            obj = prolong(obj, Int(pref.fixedLength))
        end
        return obj
    elseif obj.ishappy
        if pref.useTurbo
            obj = constructorTurbo(obj, op, pref)
        end
        return obj
    end

    # Not happy: deal with NaNs/extrapolation.
    if pref.extrapolate
        if any(isnan, obj.coeffs[2:end-1, :])
            cheb_error("CHEBFUN:CHEBTECH2:chebtech2:nanEval",
                       "Function returned NaN when evaluated.")
        end
        valuesTemp = extrapolate(obj, values)[1]
        obj.coeffs = vals2coeffs(T, valuesTemp)
    elseif any(isnan, obj.coeffs)
        cheb_error("CHEBFUN:CHEBTECH2:chebtech2:nanEval2",
                   "Function returned NaN when evaluated.")
    end
    return obj
end

"""
    chebtech2(op, data=MStruct(), pref=nothing)

MATLAB constructor `chebtech2(op, data, pref)`.  `op` may be a function
(evaluated pointwise), a `VecOp`, a matrix of values at 2nd-kind Chebyshev
points, or `ValsCoeffs(nothing, coeffs)`.
"""
chebtech2(op = nothing, data = nothing, pref = nothing) = _chebtech_construct(ChebTech2, op, data, pref)
make(::Type{ChebTech2}, args...) = chebtech2(args...)
make(f::ChebTech, args...) = make(typeof(f), args...)

"""Port of @chebtech/populate.m.  Returns (f, values)."""
function populate(f::ChebTech, op, data, pref)
    f = copy(f)
    T = typeof(f)
    if isnumeric_op(op) || op isa ValsCoeffs
        if isnumeric_op(op)
            values = floatmat(op)
            if !all(isnan, values)
                values = extrapolate(f, values)[1]
            end
            f.coeffs = vals2coeffs(T, values)
        else
            values = op.values === nothing ? zeros(0, 0) : floatmat(op.values)
            f.coeffs = op.coeffs
        end
        f.ishappy = true
        return f, values
    end

    data = copy(data)
    values = zeros(0, 0)
    ishappy = false
    while true
        values, giveUp = refine(T, op, values, pref)
        giveUp && break
        valuesTemp = copy(values)
        valuesTemp[.!isfinite.(values)] .= 0
        data.vscale = mmax(data.vscale, mmax(abs.(valuesTemp)))
        values, maskNaN, maskInf = extrapolate(f, values)
        f.coeffs = vals2coeffs(T, values)
        ishappy, cutoff = happinessCheck(f, op, values, data, pref)
        if ishappy
            f = prolong(f, cutoff)
            break
        end
        values[maskNaN, :] .= NaN
        values[maskInf, :] .= Inf
    end
    f.ishappy = ishappy
    return f, values
end

"""Port of @chebtech/happinessCheck.m.  Returns (ishappy, cutoff)."""
function happinessCheck(f::ChebTech, op = nothing, values = nothing, data = MStruct(), pref = nothing)
    if pref === nothing
        pref = techPref(f)
    end
    values = values === nothing ? zeros(0, 0) : values
    data = chebtech_parseDataInputs(data, pref)
    data.vscale = mmax(data.vscale, vscale(f))
    hc = pref.happinessCheck
    if hc isa AbstractString
        h = lowercase(hc)
        if h == "standard"
            ishappy, cutoff = standardCheck(f, values, data, pref)
        elseif h == "classic"
            ishappy, cutoff = classicCheck(f, values, data, pref)
        elseif h == "strict"
            ishappy, cutoff = strictCheck(f, values, data, pref)
        elseif h == "loose"
            ishappy, cutoff = looseCheck(f, values, data, pref)
        elseif h == "plateau"
            ishappy, cutoff = plateauCheck(f, values, data, pref)
        else
            cheb_error("CHEBFUN:CHEBTECH:happinessCheck:unknown", "Unknown happinessCheck '$hc'.")
        end
    else
        ishappy, cutoff = hc(f, values, data, pref)
    end
    if ishappy && op !== nothing && !isnumeric_op(op) && pref.sampleTest
        ishappy = sampleTest(op, values, f, data, pref)
        if !ishappy
            cutoff = size(values, 1)
        end
    end
    return ishappy, cutoff
end

"""Port of @chebtech/standardCheck.m."""
function standardCheck(f::ChebTech, values = nothing, data = MStruct(), pref = nothing)
    coeffs = f.coeffs
    n, m = size(coeffs)
    if mtrue(many(isnan.(coeffs)))
        cheb_error("CHEBFUN:CHEBTECH:standardCheck:nanEval",
                   "Function returned NaN when evaluated.")
    end
    if pref === nothing
        tol = techPref(f).chebfuneps
    elseif pref isa Number || pref isa AbstractArray
        tol = pref
    else
        tol = pref.chebfuneps
    end
    tol = rowmat(tol)
    if size(tol, 2) != m
        tol = ones(1, m) * maximum(tol)
    end
    if values === nothing || isempty(values)
        values = coeffs2vals(typeof(f), coeffs)
    end
    vscaleF = maximum(abs.(values); dims = 1)
    tol = tol .* max.(data.hscale, data.vscale ./ vscaleF)
    ishappy = falses(m)
    cutoff = zeros(Int, m)
    for k in 1:m
        cutoff[k] = standardChop(coeffs[:, k], tol[k])
        ishappy[k] = cutoff[k] < n
        ishappy[k] || break
    end
    return all(ishappy), maximum(cutoff)
end

"""Port of @chebtech/sampleTest.m."""
function sampleTest(op, values, f::ChebTech, data, pref)
    tol = sqrt(max(eps(), pref.chebfuneps))
    vscaleF = maximum(abs.(values); dims = 1)
    tol = tol .* max.(data.hscale .* vscaleF, data.vscale)
    xeval = [-0.357998918959666, 0.036785641195074]
    vFun = feval(f, xeval)
    vOp = evalop(op, xeval)
    err = abs.(vOp .- vFun)
    return all(maximum(abs.(err); dims = 1) .<= tol)
end

"""Port of @chebtech/extrapolate.m.  Returns (values, maskNaN, maskInf)."""
function extrapolate(f::ChebTech, values)
    values = copy(floatmat(values))
    maskNaN = vec(any(isnan.(values); dims = 2))
    maskInf = vec(any(isinf.(values); dims = 2))
    mask = maskNaN .| maskInf
    if any(mask)
        n = size(values, 1)
        x = chebpts(typeof(f), n)
        xgood = x[.!mask]
        isempty(xgood) && cheb_error("CHEBFUN:CHEBTECH:extrapolate:nansInfs",
                                     "Too many NaNs/Infs to handle.")
        xbad = x[mask]
        w = barywts(typeof(f), n)
        w = w[.!mask]
        for k in eachindex(xbad)
            w = w .* (xgood .- xbad[k])
        end
        newvals = zeros(eltype(values), length(xbad), size(values, 2))
        good = values[.!mask, :]
        for k in eachindex(xbad)
            w2 = w ./ (xbad[k] .- xgood)
            newvals[k, :] = (transpose(w2) * good) ./ sum(w2)
        end
        values[mask, :] = newvals
    end
    return values, maskNaN, maskInf
end

"""Port of @chebtech/prolong.m."""
function prolong(f::ChebTech, nOut::Integer)
    nIn = size(f.coeffs, 1)
    nDiff = nOut - nIn
    nDiff == 0 && return f
    f = copy(f)
    if nDiff > 0
        m = size(f.coeffs, 2)
        f.coeffs = [f.coeffs; zeros(eltype(f.coeffs), nDiff, m)]
    else
        f.coeffs = f.coeffs[1:max(nOut, 0), :]
    end
    return f
end

"""Port of @chebtech/vscale.m (returns a scalar or a 1 x m row)."""
function vscale(f::ChebTech)
    c = f.coeffs
    if isempty(c)
        return 0.0
    elseif size(c, 1) == 1
        return abs.(c)
    end
    vals = coeffs2vals(typeof(f), c)
    return maximum(abs.(vals); dims = 1)
end

Base.isempty(f::ChebTech) = isempty(f.coeffs)
Base.length(f::ChebTech) = size(f.coeffs, 1)
Base.size(f::ChebTech) = size(f.coeffs)
Base.size(f::ChebTech, d::Integer) = size(f.coeffs, d)
ishappy(f::ChebTech) = f.ishappy

"""Port of @chebtech/feval.m.  Evaluate at x (scalar, vector or matrix)."""
function feval(f::ChebTech, x)
    isempty(f) && return Float64[]
    n, m = size(f)
    if x isa Number
        y = clenshaw([x], f.coeffs)
        return m == 1 ? y[1] : y
    end
    sizex = size(x)
    xv = vec(x)
    if n <= 4000 || length(xv) <= 4000
        y = clenshaw(xv, f.coeffs)
    else
        y = chebfun_ndct(xv, f.coeffs)
    end
    if m == 1
        return x isa AbstractVector ? vec(y) : reshape(y, sizex)
    end
    return y
end
(f::ChebTech)(x) = feval(f, x)

"""Port of @chebtech/clenshaw.m (returns length(x) x m Matrix)."""
function clenshaw(x::AbstractVector, c::AbstractMatrix)
    if size(c, 2) == 1
        return reshape(_clenshaw_scl(x, view(c, :, 1)), :, 1)
    end
    return _clenshaw_vec(x, c)
end
clenshaw(x::AbstractVector, c::AbstractVector) = _clenshaw_scl(x, c)

function _clenshaw_scl(x::AbstractVector, c::AbstractVector)
    T = promote_type(eltype(x), eltype(c), Float64)
    nx = length(x)
    y = Vector{T}(undef, nx)
    n = length(c) - 1
    @inbounds for i in 1:nx
        xi = 2 * x[i]
        bk1 = zero(T)
        bk2 = zero(T)
        for k in (n+1):-2:3
            bk2 = c[k] + xi * bk1 - bk2
            bk1 = c[k-1] + xi * bk2 - bk1
        end
        if isodd(n)
            tmp = bk1
            bk1 = c[2] + xi * bk1 - bk2
            bk2 = tmp
        end
        y[i] = c[1] + 0.5 * xi * bk1 - bk2
    end
    return y
end

function _clenshaw_vec(x::AbstractVector, c::AbstractMatrix)
    m = size(c, 2)
    T = promote_type(eltype(x), eltype(c), Float64)
    y = Matrix{T}(undef, length(x), m)
    for j in 1:m
        y[:, j] = _clenshaw_scl(x, view(c, :, j))
    end
    return y
end

"""Port of @chebtech/lval.m (value at -1; 1 x m row)."""
function lval(f::ChebTech)
    c = copy(f.coeffs)
    c[2:2:end, :] .= -c[2:2:end, :]
    return sum(c; dims = 1)
end
"""Port of @chebtech/rval.m (value at +1; 1 x m row)."""
rval(f::ChebTech) = sum(f.coeffs; dims = 1)

"""Port of @chebtech/points.m."""
points(f::ChebTech) = chebpts(typeof(f), length(f))

"""Port of chebtech get.m (subset)."""
function get(f::ChebTech, prop::Union{Symbol,AbstractString})
    p = Symbol(prop)
    if p === :points
        return points(f)
    elseif p === :values
        return coeffs2vals(typeof(f), f.coeffs)
    elseif p === :coeffs
        return f.coeffs
    elseif p === :vscale
        return vscale(f)
    elseif p === :ishappy
        return f.ishappy
    elseif p === :lval
        return lval(f)
    elseif p === :rval
        return rval(f)
    elseif p === :tech
        return typeof(f)
    end
    return getproperty(f, p)
end
