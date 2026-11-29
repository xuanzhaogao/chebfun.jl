# Arithmetic and elementary functions of @chebfun (vertical-slice versions;
# owned by the chebfun-arith port).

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
