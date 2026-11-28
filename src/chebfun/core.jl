# Core of @chebfun (minimal vertical slice: construction without splitting,
# evaluation, basic arithmetic and calculus).  To be completed by porting the
# remaining @chebfun/*.m files.

"""
    chebfun(op, [dom], [n], options...; kw...)

Construct a ChebFun (port of the MATLAB `chebfun` constructor).

* `op`: a Julia function (evaluated pointwise), a `VecOp`, a number, a vector
  or matrix of values at Chebyshev points, or a ChebFun.
* `dom`: a vector of breakpoints (default `chebfunpref().domain`).
* `n`: fixed number of points.
* options: MATLAB-style strings, e.g. `"splitting", "on"`, `"coeffs"`,
  `"trig"`, or keyword arguments (`splitting=true`, `trig=true`, ...).
"""
function chebfun(args...; kw...)
    if isempty(args) || (args[1] isa AbstractArray && isempty(args[1]))
        return ChebFun()
    end
    op = args[1]
    if op isa AbstractVector && !isempty(op) && all(x -> x isa Fun, op)
        length(args) > 1 && cheb_error("CHEBFUN:CHEBFUN:chebfun:nargin",
                                       "Only one input is allowed when passing an array of FUNs.")
        funs = Vector{Fun}(op)
        dom = munique(vcat([f.domain for f in funs]...))
        return ChebFun(dom, funs, chebfun_getValuesAtBreakpoints(funs, dom), false)
    end
    op, dom, data, pref, flags = chebfun_parseInputs(args...; kw...)
    flags.done && return ChebFun()
    if op isa ChebFun && flags.trunc != false
        f = op
    else
        funs, ends = chebfun_constructor(op, dom, data, pref)
        if flags.doubleLength
            pref.techPrefs.fixedLength = 2 * length(funs[1]) - 1
            funs, ends = chebfun_constructor(op, dom, data, pref)
        end
        f = ChebFun(ends, funs, chebfun_getValuesAtBreakpoints(funs, ends, op), false)
        index = findall(x -> !(x in dom), ends)
        f = merge(f, index, pref)
    end
    if flags.trunc != false
        f = truncate(f, flags.trunc)
    end
    return f
end
ChebFun(op::Union{Function,Number}, args...; kw...) = chebfun(op, args...; kw...)

# Flags returned by parseInputs.
mutable struct _ChebfunFlags
    done::Bool
    doubleLength::Bool
    trunc::Any
end

"""
Port of the private `parseInputs` in @chebfun/chebfun.m (subset; the full
port lives in the chebfun component).
"""
function chebfun_parseInputs(op, args...; kw...)
    flags = _ChebfunFlags(false, false, false)
    data = MStruct(hscale = nothing, vscale = nothing, exponents = nothing, singType = nothing)
    args = collect(Any, args)
    pref = chebfunpref()
    dom = nothing
    if !isempty(args) && (args[1] isa AbstractVector{<:Real} || args[1] isa Tuple)
        dom = Float64.(collect(args[1]))
        popfirst!(args)
    end
    prefWasPassed = false
    keywordPrefs = MStruct()
    isPeriodic = false
    coeffInput = false
    while !isempty(args)
        a = args[1]
        if a isa ChebfunPref || a isa MStruct
            prefWasPassed && cheb_error("CHEBFUN:CHEBFUN:parseInputs:twoPrefs",
                                        "Multiple preference inputs are not allowed.")
            pref = chebfunpref(a)
            prefWasPassed = true
            popfirst!(args)
        elseif a isa Integer || (a isa Real && isinteger(a) && !(a isa Bool))
            keywordPrefs.techPrefs = MStruct(fixedLength = Int(a))
            popfirst!(args)
        elseif a isa AbstractString || a isa Symbol
            s = lowercase(String(a))
            if s == "equi"
                keywordPrefs.enableFunqui = true
                popfirst!(args)
            elseif s in ("vectorize", "vectorise", "novectorcheck")
                popfirst!(args)
            elseif s in ("coeffs", "coeff")
                coeffInput = true
                popfirst!(args)
            elseif s in ("trig", "periodic")
                isPeriodic = true
                popfirst!(args)
            elseif s == "doublelength"
                flags.doubleLength = true
                popfirst!(args)
            elseif s == "splitting" || s == "blowup" || s == "extrapolate" ||
                   s == "sampletest" || s == "enabledeltafunctions"
                length(args) >= 2 || cheb_error("CHEBFUN:CHEBFUN:parseInputs:badInput",
                                               "Missing value for option $(a).")
                v = _onoff(args[2])
                name = Dict("splitting" => :splitting, "blowup" => :blowup,
                            "extrapolate" => :extrapolate, "sampletest" => :sampleTest,
                            "enabledeltafunctions" => :enableDeltaFunctions)[s]
                if name in (:extrapolate, :sampleTest)
                    tp = isfield(keywordPrefs, :techPrefs) ? keywordPrefs.techPrefs : MStruct()
                    setproperty!(tp, name, v)
                    keywordPrefs.techPrefs = tp
                else
                    setproperty!(keywordPrefs, name, v)
                end
                popfirst!(args); popfirst!(args)
            elseif s == "tech"
                keywordPrefs.tech = args[2]
                popfirst!(args); popfirst!(args)
            elseif s == "vscale" || s == "hscale"
                setproperty!(data, Symbol(s), args[2])
                popfirst!(args); popfirst!(args)
            elseif s == "exps" || s == "exponents"
                data.exponents = args[2]
                keywordPrefs.blowup = true
                popfirst!(args); popfirst!(args)
            elseif s == "maxlength" || s == "minsamples" || s == "chebfuneps" || s == "eps"
                tp = isfield(keywordPrefs, :techPrefs) ? keywordPrefs.techPrefs : MStruct()
                nm = s == "maxlength" ? :maxLength : s == "minsamples" ? :minSamples : :chebfuneps
                setproperty!(tp, nm, args[2])
                keywordPrefs.techPrefs = tp
                popfirst!(args); popfirst!(args)
            elseif s == "trunc"
                flags.trunc = args[2]
                popfirst!(args); popfirst!(args)
            else
                cheb_error("CHEBFUN:CHEBFUN:parseInputs:badInput",
                           "Could not parse input argument sequence ($(a)).")
            end
        else
            cheb_error("CHEBFUN:CHEBFUN:parseInputs:badInput",
                       "Could not parse input argument sequence.")
        end
    end
    # Keyword arguments (Julia style).
    for (k, v) in kw
        if k in (:splitting, :blowup, :enableDeltaFunctions, :enableFunqui)
            setproperty!(keywordPrefs, k, _onoff(v))
        elseif k in (:trig, :periodic)
            isPeriodic = _onoff(v)
        elseif k === :coeffs
            coeffInput = _onoff(v)
        elseif k === :tech
            keywordPrefs.tech = v
        elseif k in (:vscale, :hscale, :exponents, :singType)
            setproperty!(data, k, v)
        elseif k === :trunc
            flags.trunc = v
        elseif k === :doubleLength
            flags.doubleLength = _onoff(v)
        else
            tp = isfield(keywordPrefs, :techPrefs) ? keywordPrefs.techPrefs : MStruct()
            setproperty!(tp, k, v)
            keywordPrefs.techPrefs = tp
        end
    end
    if isPeriodic
        keywordPrefs.tech = TrigTech
    end
    pref = chebfunpref(pref, keywordPrefs)
    if dom === nothing
        dom = Float64.(pref.domain)
    end
    if op isa AbstractString
        op = chebfun_str2op(op)
    end
    if coeffInput
        op = ValsCoeffs(nothing, floatmat(op))
    elseif op isa Number
        op = fill(float(op), 1, 1)
    elseif op isa AbstractVector{<:Number}
        op = reshape(float.(op), :, 1)
    end
    if op isa ChebFun
        op = VecOp(x -> feval(op, x))
    end
    return op, dom, data, pref, flags
end

_onoff(v::Bool) = v
_onoff(v::Number) = v != 0
_onoff(v::AbstractString) = lowercase(v) in ("on", "true", "1", "yes")
_onoff(v::Symbol) = _onoff(String(v))

chebfun_str2op(s::AbstractString) =
    cheb_error("CHEBFUN:CHEBFUN:str2op:notSupported",
               "String inputs are not supported in Julia; pass a function, e.g. x -> sin(x).")

"""Port of @chebfun/constructor.m (no-splitting branch; splitting is in the
chebfun component)."""
function chebfun_constructor(op, dom, data, pref)
    data = copy(data)
    numIntervals = length(dom) - 1
    data.hscale = norm(dom, Inf)
    if isinf(data.hscale)
        data.hscale = 1.0
    end
    if data.vscale === nothing || _isemptyval(data.vscale)
        data.vscale = 0.0
    end
    if op isa AbstractVector && !(op isa AbstractVector{<:Number}) && length(op) != numIntervals
        cheb_error("CHEBFUN:CHEBFUN:constructor:cellInput",
                   "Number of cell elements in OP must match the number of intervals in DOMAIN.")
    end
    if pref.splitting
        return chebfun_constructorSplit(op, dom, data, pref)
    else
        return chebfun_constructorNoSplit(op, dom, data, pref)
    end
end

_iscellop(op) = op isa AbstractVector && !(op isa AbstractVector{<:Number})

function chebfun_constructorNoSplit(op, domain, data, pref)
    numIntervals = length(domain) - 1
    ends = Float64.(domain)
    funs = Vector{Fun}(undef, numIntervals)
    warningThrown = false
    singDetect = pref.blowup
    exps = data.exponents
    singTypes = data.singType
    for k in 1:numIntervals
        endsk = ends[k:k+1]
        opk = _iscellop(op) ? op[k] : op
        if singDetect
            if !_isemptyval(exps)
                data.exponents = exps[2k-1:2k]
            end
            if !_isemptyval(singTypes) && !(singTypes isa AbstractString)
                data.singType = singTypes[2k-1:2k]
            end
        end
        funk, happy, vs = chebfun_getFun(opk, endsk, data, pref)
        funs[k] = funk
        data.vscale = vs
        if !happy && !warningThrown
            str = pref.tech === TrigTech ? "a non-trig representation" : "'splitting on'"
            cheb_warn("CHEBFUN:CHEBFUN:constructor:notResolved",
                      "Function not resolved using $(pref.techPrefs.maxLength) pts. Have you tried $str?")
            warningThrown = true
        end
    end
    return funs, ends
end

function chebfun_getFun(op, dom, data, pref)
    if dom[2] - dom[1] < 4 * 1e-14 * data.hscale && !isnumeric_op(op) && !(op isa ValsCoeffs)
        c = evalop(op, [mean(dom)])
        op = c
    end
    data = copy(data)
    data.domain = dom
    g = fun_constructor(op, data, pref)
    happy = get(g, :ishappy)
    if happy
        vs = maximum([maximum(rowmat(data.vscale)); vec(get(g, :vscale))])
    else
        vs = data.vscale
    end
    return g, happy, vs
end

"""Port of chebfun.getValuesAtBreakpoints."""
function chebfun_getValuesAtBreakpoints(funs, ends, op = nothing)
    numFuns = length(funs)
    if numFuns == 1 && isempty(funs[1])
        return zeros(0, 0)
    end
    numCols = size(funs[1], 2)
    if op === nothing || isnumeric_op(op) || op isa ValsCoeffs || _iscellop(op)
        lv = rowmat(lval(funs[1]))
        T = eltype(lv)
        for k in 1:numFuns
            T = promote_type(T, eltype(rowmat(lval(funs[k]))), eltype(rowmat(rval(funs[k]))))
        end
        vals = zeros(T, numFuns + 1, numCols)
        vals[1, :] = lv
        for k in 2:numFuns
            vals[k, :] = (rowmat(rval(funs[k-1])) .+ rowmat(lval(funs[k]))) ./ 2
        end
        vals[numFuns+1, :] = rowmat(rval(funs[numFuns]))
        return vals
    end
    vals = evalop(op, collect(Float64, ends))
    vals = Matrix{promote_type(eltype(vals), Float64)}(vals)
    if size(vals, 2) != numCols
        vals = repeat(vals[:, 1:1], 1, numCols)
    end
    mask = isnan.(vals)
    if any(mask[1, :])
        lvals = rowmat(lval(funs[1]))
        vals = _setmasked(vals, 1, mask[1, :], lvals)
    end
    for k in 2:numFuns
        if any(mask[k, :])
            lrvals = (rowmat(rval(funs[k-1])) .+ rowmat(lval(funs[k]))) ./ 2
            vals = _setmasked(vals, k, mask[k, :], lrvals)
        end
    end
    if any(mask[numFuns+1, :])
        rvals = rowmat(rval(funs[numFuns]))
        vals = _setmasked(vals, numFuns + 1, mask[numFuns+1, :], rvals)
    end
    return vals
end
function _setmasked(vals, row, m, newrow)
    T = promote_type(eltype(vals), eltype(newrow))
    vals = Matrix{T}(vals)
    vals[row, m] = newrow[1, m]
    return vals
end

# ------------------------------------------------------------- queries ------
Base.isempty(f::ChebFun) = isempty(f.funs)
domain(f::ChebFun) = f.isTransposed ? f.domain : f.domain
"""Number of columns of an array-valued chebfun."""
numColumns(f::ChebFun) = isempty(f) ? 0 : size(f.funs[1], 2)
function Base.length(f::ChebFun)
    isempty(f) && return 0
    return sum(length(g) for g in f.funs)
end
function Base.size(f::ChebFun)
    isempty(f) && return (0, 0)
    m = numColumns(f)
    return f.isTransposed ? (m, Inf) : (Inf, m)
end
Base.size(f::ChebFun, d::Integer) = size(f)[d]
hscale(f::ChebFun) = norm(f.domain, Inf) |> x -> isinf(x) ? 1.0 : x
function vscale(f::ChebFun)
    isempty(f) && return 0.0
    v = reduce((a, b) -> max.(a, b), [rowmat(vscale(g)) for g in f.funs])
    return length(v) == 1 ? v[1] : v
end
ishappy(f::ChebFun) = all(ishappy(g) for g in f.funs)
Base.isreal(f::ChebFun) = all(isreal(g) for g in f.funs) && isreal(f.pointValues)

# ---------------------------------------------------------- evaluation ------
"""
    feval(f::ChebFun, x)     /  f(x)

Port of @chebfun/feval.m.  `x` may be a number, vector or matrix; the strings
"left"/"start"/"-" and "right"/"end"/"+" give the end values.
"""
function feval(F::ChebFun, x, lr = nothing)
    isempty(F) && return Float64[]
    if x isa AbstractString || x isa Symbol
        s = lowercase(String(x))
        if s in ("left", "start", "-")
            out = F.pointValues[1, :]
        elseif s in ("right", "end", "+")
            out = F.pointValues[end, :]
        else
            cheb_error("CHEBFUN:CHEBFUN:feval:strInput", "Unknown input argument \"$x\".")
        end
        return length(out) == 1 ? out[1] : (F.isTransposed ? out : permutedims(out))
    end
    if x isa ChebFun
        return compose(x, F)
    end
    if x isa Number
        out = _chebfun_columnFeval(F, [x], lr)
        return size(out, 2) == 1 ? out[1] : (F.isTransposed ? vec(out) : out)
    end
    out = _chebfun_columnFeval(F, vec(x), lr)
    m = size(out, 2)
    if m == 1
        res = x isa AbstractVector ? vec(out) : reshape(out, size(x))
        return F.isTransposed && x isa AbstractVector ? permutedims(res) : res
    end
    return F.isTransposed ? permutedims(out) : out
end
(f::ChebFun)(x) = feval(f, x)
(f::ChebFun)(x, lr) = feval(f, x, lr)

function _chebfun_columnFeval(f::ChebFun, x::AbstractVector, lr)
    funs = f.funs
    dom = f.domain
    numFuns = length(funs)
    leftFlag = false
    rightFlag = false
    if lr !== nothing
        s = lowercase(String(lr))
        leftFlag = s in ("left", "-")
        rightFlag = s in ("right", "+")
        (leftFlag || rightFlag) || cheb_error("CHEBFUN:CHEBFUN:feval:leftRightChar",
                                              "Unknown input argument \"$lr\".")
    end
    if numFuns == 1
        out = feval_mat(funs[1], x)
        numCols = size(out, 2)
    else
        numCols = numColumns(f)
        T = Float64
        out = zeros(ComplexF64, length(x), numCols)
        domInf = [-Inf; dom[2:end-1]; Inf]
        xReal = real.(x)
        for k in 1:numFuns
            I = (xReal .>= domInf[k]) .& (xReal .< domInf[k+1])
            if any(I)
                out[I, :] = feval_mat(funs[k], x[I])
            end
        end
        out = narrowreal(out)
    end
    idx = [findfirst(==(xi), dom) for xi in x]
    xAtBreaks = idx .!== nothing
    if any(xAtBreaks)
        if leftFlag
            rvals = vcat([rowmat(rval(g)) for g in funs]...)
            pointValues = [f.pointValues[1:1, :]; rvals]
        elseif rightFlag
            lvals = vcat([rowmat(lval(g)) for g in funs]...)
            pointValues = [lvals; f.pointValues[end:end, :]]
        else
            pointValues = f.pointValues
        end
        T = promote_type(eltype(out), eltype(pointValues))
        out = Matrix{T}(out)
        for k in findall(xAtBreaks)
            out[k, :] = pointValues[idx[k], :]
        end
    end
    return out
end

# ---------------------------------------------------------- arithmetic ------
function _samebreaks(f::ChebFun, g::ChebFun)
    length(f.domain) == length(g.domain) && f.domain == g.domain
end

"""Port of @chebfun/plus.m (same-breakpoint case; the general case uses
`overlap`, ported in the chebfun component)."""
function plus(f::ChebFun, g::ChebFun)
    (isempty(f) || isempty(g)) && return ChebFun()
    if !_samebreaks(f, g)
        f, g = overlap(f, g)
    end
    h = copy(f)
    h.funs = [plus(f.funs[k], g.funs[k]) for k in eachindex(f.funs)]
    h.pointValues = f.pointValues .+ g.pointValues
    return h
end
function plus(f::ChebFun, c::Union{Number,AbstractVecOrMat{<:Number}})
    isempty(f) && return ChebFun()
    h = copy(f)
    cc = c isa Number ? c : (f.isTransposed ? transpose(c) : rowmat(c))
    h.funs = [plus(g, cc) for g in f.funs]
    h.pointValues = f.pointValues .+ cc
    return h
end
plus(c::Union{Number,AbstractVecOrMat{<:Number}}, f::ChebFun) = plus(f, c)
function uminus(f::ChebFun)
    h = copy(f)
    h.funs = [uminus(g) for g in f.funs]
    h.pointValues = -f.pointValues
    return h
end
minus(f::ChebFun, g::ChebFun) = plus(f, uminus(g))
minus(f::ChebFun, c) = plus(f, -c)
minus(c, f::ChebFun) = plus(uminus(f), c)

"""Port of @chebfun/times.m (same-breakpoint smooth case)."""
function times(f::ChebFun, g::ChebFun)
    (isempty(f) || isempty(g)) && return ChebFun()
    if !_samebreaks(f, g)
        f, g = overlap(f, g)
    end
    h = copy(f)
    h.funs = [times(f.funs[k], g.funs[k]) for k in eachindex(f.funs)]
    h.pointValues = f.pointValues .* g.pointValues
    return h
end
function times(f::ChebFun, c::Union{Number,AbstractVecOrMat{<:Number}})
    isempty(f) && return ChebFun()
    h = copy(f)
    cc = c isa Number ? c : rowmat(c)
    h.funs = [times(g, cc) for g in f.funs]
    h.pointValues = f.pointValues .* cc
    return h
end
times(c::Union{Number,AbstractVecOrMat{<:Number}}, f::ChebFun) = times(f, c)

+(f::ChebFun, g::ChebFun) = plus(f, g)
+(f::ChebFun, c::Number) = plus(f, c)
+(c::Number, f::ChebFun) = plus(f, c)
+(f::ChebFun) = f
-(f::ChebFun, g::ChebFun) = minus(f, g)
-(f::ChebFun, c::Number) = minus(f, c)
-(c::Number, f::ChebFun) = minus(c, f)
-(f::ChebFun) = uminus(f)

"""MATLAB mtimes: chebfun*chebfun of the same orientation is pointwise; a
row times a column is an inner product."""
function mtimes(f::ChebFun, g::ChebFun)
    if f.isTransposed == g.isTransposed
        return times(f, g)
    elseif f.isTransposed && !g.isTransposed
        return innerProduct(conj(f), g)
    else
        return chebfun2_outerProduct(f, g)
    end
end
mtimes(f::ChebFun, c::Number) = times(f, c)
mtimes(c::Number, f::ChebFun) = times(f, c)
*(f::ChebFun, g::ChebFun) = mtimes(f, g)
*(f::ChebFun, c::Number) = mtimes(f, c)
*(c::Number, f::ChebFun) = mtimes(c, f)
/(f::ChebFun, c::Number) = times(f, 1 / c)

# ------------------------------------------------------------ calculus ------
"""Port of @chebfun/sum.m (definite integral over the whole domain)."""
function sum(f::ChebFun)
    isempty(f) && return 0.0
    out = sum(rowmat(sum(g)) for g in f.funs)
    out = f.isTransposed ? permutedims(out) : out
    return length(out) == 1 ? out[1] : out
end

"""Port of @chebfun/diff.m (smooth case)."""
function diff(f::ChebFun, n::Integer = 1)
    h = copy(f)
    h.funs = [diff(g, n) for g in f.funs]
    h.pointValues = chebfun_getValuesAtBreakpoints(h.funs, h.domain)
    return h
end

"""Port of @chebfun/cumsum.m (smooth case)."""
function cumsum(f::ChebFun)
    h = copy(f)
    funs = Vector{Fun}(undef, length(f.funs))
    rv = zeros(1, numColumns(f))
    for k in eachindex(f.funs)
        g = cumsum(f.funs[k])
        g = plus(g, rv .- rowmat(lval(g)))
        rv = rowmat(rval(g))
        funs[k] = g
    end
    h.funs = funs
    h.pointValues = chebfun_getValuesAtBreakpoints(funs, h.domain)
    return h
end

# --------------------------------------------------------- compose ----------
"""
    compose(f::ChebFun, op)

Minimal port of @chebfun/compose.m for smooth ops (no breakpoint detection).
"""
function compose(f::ChebFun, op, g = nothing, pref = nothing)
    h = copy(f)
    if g === nothing
        h.funs = [compose(fk, op) for fk in f.funs]
        h.pointValues = applyelem(op, f.pointValues)
    else
        h.funs = [compose(f.funs[k], op, g.funs[k]) for k in eachindex(f.funs)]
        h.pointValues = applyelem(op, f.pointValues, g.pointValues)
    end
    return h
end

for (fn, mf) in ((:sin, :sin), (:cos, :cos), (:exp, :exp), (:sinh, :sinh), (:cosh, :cosh),
                 (:tanh, :tanh), (:atan, :atan), (:sqrt, :msqrt))
    @eval Base.$fn(f::ChebFun) = compose(f, $mf)
end

# -------------------------------------------------------------- display -----
function Base.show(io::IO, f::ChebFun)
    if isempty(f)
        print(io, "empty chebfun")
        return
    end
    m = numColumns(f)
    s = f.isTransposed ? "row" : "column"
    nm = m > 1 ? "chebfun $s ($m smooth columns)" : "chebfun $s ($(length(f.funs)) smooth piece$(length(f.funs) > 1 ? "s" : ""))"
    println(io, nm)
    println(io, "       interval       length     endpoint values")
    for (k, g) in enumerate(f.funs)
        lv = rowmat(lval(g))
        rv = rowmat(rval(g))
        @printf(io, "[%9.2g,%9.2g]   %6d %12.2g %12.2g\n", g.domain[1], g.domain[2],
                length(g), real(lv[1]), real(rv[1]))
    end
    @printf(io, "vertical scale = %4.2g", maximum(rowmat(vscale(f))))
end

"""Port of @chebfun/merge.m -- stub: returns f unchanged (to be ported)."""
merge(f::ChebFun, index = nothing, pref = nothing) = f
