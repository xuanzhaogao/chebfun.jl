# Core of @fun / @classicfun / @bndfun / @mapping (minimal vertical slice).

# ------------------------------------------------------------- mapping -------
"""Port of mapping.linear: the affine map from [-1,1] to [a,b]."""
function mapping_linear(ends)
    a = float(ends[1])
    b = float(ends[2])
    For = y -> b .* (y .+ 1) ./ 2 .+ a .* (1 .- y) ./ 2
    Der = y -> (b - a) / 2 .+ 0 .* y
    Inv = x -> (x .- a) ./ (b - a) .- (b .- x) ./ (b - a)
    return Mapping(For, Der, Inv)
end
feval(m::Mapping, x) = m.For(x)
(m::Mapping)(x) = m.For(x)
"""Port of mapping/inv."""
function Base.inv(m::Mapping)
    D = m.Der
    return Mapping(m.Inv, x -> 1 ./ D(x), m.For)
end

# ------------------------------------------------------------------ fun ------
"""
    fun_constructor(op, data, pref)

Port of `fun.constructor`: returns `op` if it is already a Fun, otherwise a
ClassicFun (BndFun or UnbndFun depending on the domain).
"""
function fun_constructor(op, data = MStruct(), pref = nothing)
    pref = pref === nothing ? chebfunpref() : chebfunpref(pref)
    op isa Fun && return op
    return classicfun_constructor(op, data, pref)
end

"""Port of `classicfun.constructor`."""
function classicfun_constructor(op, data = MStruct(), pref = nothing)
    pref = pref === nothing ? chebfunpref() : chebfunpref(pref)
    data = data === nothing ? MStruct() : copy(data)
    if !isfield(data, :domain) || _isemptyval(data.domain)
        data.domain = pref.domain
    end
    if !any(isinf, data.domain)
        return bndfun(op, data, pref)
    else
        return unbndfun(op, data, pref)
    end
end

"""
    onefun_constructor(op, data, pref)

Port of `onefun.constructor` / `smoothfun.constructor`.
"""
function onefun_constructor(op, data = MStruct(), pref = nothing)
    pref = pref === nothing ? chebfunpref() : chebfunpref(pref)
    op isa OneFun && return op
    if pref.blowup || (isfield(data, :exponents) && !_isemptyval(data.exponents) &&
                       any(!iszero, data.exponents))
        obj = singfun(op, data, pref)
        if issmooth(obj)
            obj = obj.smoothPart
        end
        return obj
    end
    return smoothfun_constructor(op, data, pref)
end

function smoothfun_constructor(op, data = MStruct(), pref = nothing)
    pref = pref === nothing ? chebfunpref() : chebfunpref(pref)
    if pref.enableFunqui
        op = funqui(op)
    end
    return make(pref.tech, op, data, pref)
end

# --------------------------------------------------------------- bndfun ------
"""Port of bndfun.createMap."""
createMap(::Type{BndFun}, ends) = mapping_linear(ends)

"""
    bndfun(op, data=MStruct(), pref=nothing)

MATLAB constructor `bndfun(op, data, pref)`.
"""
function bndfun(op = nothing, data = MStruct(), pref = nothing)
    if op === nothing || (op isa AbstractArray && isempty(op))
        return BndFun(Float64[], nothing, nothing)
    end
    data = data === nothing ? MStruct() : copy(data)
    pref = pref === nothing ? chebfunpref() : chebfunpref(pref)
    if !isfield(data, :domain) || _isemptyval(data.domain)
        data.domain = pref.domain
    end
    if !isfield(data, :hscale) || _isemptyval(data.hscale)
        data.hscale = norm(data.domain, Inf)
    end
    dom = Float64.(vec(data.domain))
    if length(dom) != 2 || dom[2] - dom[1] <= 0
        cheb_error("CHEBFUN:BNDFUN:bndfun:badDomain",
                   "Domain argument should be a row vector with two entries in increasing order.")
    elseif any(isinf, dom)
        cheb_error("CHEBFUN:BNDFUN:bndfun:unboundedDomain",
                   "Should not encounter unbounded domain in bndfun class.")
    end
    data.hscale = data.hscale / (dom[2] - dom[1])
    linmap = createMap(BndFun, dom)
    if !isnumeric_op(op) && !(op isa ValsCoeffs) && !(op isa OneFun) && dom != [-1.0, 1.0]
        op = opcompose(op, linmap.For)
    end
    onefun = onefun_constructor(op, data, pref)
    return BndFun(dom, linmap, onefun)
end
make(::Type{BndFun}, args...) = bndfun(args...)

Base.isempty(f::ClassicFun) = f.onefun === nothing || isempty(f.onefun)
Base.length(f::ClassicFun) = length(f.onefun)
Base.size(f::ClassicFun) = size(f.onefun)
Base.size(f::ClassicFun, d::Integer) = size(f.onefun, d)
ishappy(f::ClassicFun) = ishappy(f.onefun)
vscale(f::ClassicFun) = vscale(f.onefun)
lval(f::ClassicFun) = lval(f.onefun)
rval(f::ClassicFun) = rval(f.onefun)
Base.isreal(f::ClassicFun) = isreal(f.onefun)
isPeriodicTech(f::ClassicFun) = isPeriodicTech(f.onefun)
isPeriodicTech(f::SmoothFun) = false

"""Port of @classicfun/get.m."""
function get(f::ClassicFun, prop::Union{Symbol,AbstractString})
    p = Symbol(prop)
    p === :domain && return f.domain
    p === :onefun && return f.onefun
    p === :mapping && return f.mapping
    if p === :exponents
        return f.onefun isa SingFun ? get(f.onefun, :exponents) : [0.0, 0.0]
    end
    p === :deltas && return zeros(0, 0)
    if p === :points
        return f.mapping.For(get(f.onefun, :points))
    end
    return get(f.onefun, p)
end

"""Port of @bndfun/feval.m."""
function feval(f::BndFun, x)
    z = f.mapping.Inv(x)
    return feval(f.onefun, z)
end
(f::Fun)(x) = feval(f, x)

"""Port of @bndfun/sum.m."""
function sum(f::BndFun, dim::Integer = 1)
    if dim == 2
        f = copy(f)
        f.onefun = sum(f.onefun, 2)
        return f
    end
    rescaleFactor = 0.5 * (f.domain[2] - f.domain[1])
    return sum(f.onefun) .* rescaleFactor
end

"""Port of @bndfun/cumsum.m (smooth case)."""
function cumsum(f::BndFun, dim::Integer = 1)
    isempty(f) && return f
    f = copy(f)
    if dim == 1
        g = cumsum(f.onefun)
        f.onefun = times(g, 0.5 * (f.domain[2] - f.domain[1]))
    else
        f.onefun = cumsum(f.onefun, dim)
    end
    return f
end

"""Port of @bndfun/diff.m."""
function diff(f::BndFun, k::Integer = 1, dim::Integer = 1)
    f = copy(f)
    rescaleFactork = (0.5 * (f.domain[2] - f.domain[1]))^k
    if dim == 1
        f.onefun = times(diff(f.onefun, k, dim), 1 / rescaleFactork)
    else
        f.onefun = diff(f.onefun, k, dim)
    end
    return f
end

"""Port of @classicfun/plus.m."""
function plus(f::ClassicFun, g::ClassicFun)
    (isempty(f) || isempty(g)) && return typeof(f)(Float64[], nothing, nothing)
    f = copy(f)
    f.onefun = plus(f.onefun, g.onefun)
    return f
end
function plus(f::ClassicFun, g::Union{Number,AbstractVecOrMat{<:Number}})
    isempty(f) && return f
    f = copy(f)
    f.onefun = plus(f.onefun, g)
    return f
end
plus(g::Union{Number,AbstractVecOrMat{<:Number}}, f::ClassicFun) = plus(f, g)
function uminus(f::ClassicFun)
    f = copy(f)
    f.onefun = uminus(f.onefun)
    return f
end
minus(f::ClassicFun, g::ClassicFun) = plus(f, uminus(g))
minus(f::ClassicFun, g) = plus(f, -g)
minus(g, f::ClassicFun) = plus(uminus(f), g)

"""Port of @classicfun/times.m."""
function times(f::ClassicFun, g::ClassicFun, args...)
    (isempty(f) || isempty(g)) && return typeof(f)(Float64[], nothing, nothing)
    f = copy(f)
    f.onefun = times(f.onefun, g.onefun, args...)
    return f
end
function times(f::ClassicFun, g::Union{Number,AbstractVecOrMat{<:Number}}, args...)
    isempty(f) && return f
    f = copy(f)
    f.onefun = times(f.onefun, g, args...)
    return f
end
times(g::Union{Number,AbstractVecOrMat{<:Number}}, f::ClassicFun, args...) = times(f, g, args...)

"""Port of @bndfun/compose.m."""
function compose(f::BndFun, op, g = nothing, data = nothing, pref = nothing)
    f = copy(f)
    if g === nothing && data === nothing
        if op isa BndFun
            gg = op
            fMapped = gg.mapping.Inv(f.onefun)
            f.onefun = compose(fMapped, gg.onefun)
        else
            f.onefun = compose(f.onefun, op)
        end
    elseif data === nothing
        f.onefun = compose(f.onefun, op, g.onefun)
    else
        pref = pref === nothing ? chebfunpref() : chebfunpref(pref)
        if g === nothing
            f.onefun = compose(f.onefun, op, nothing, data, pref)
        else
            f.onefun = compose(f.onefun, op, g.onefun, data, pref)
        end
    end
    return f
end
