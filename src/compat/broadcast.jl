# Eager broadcasting for Chebfun objects.
#
# MATLAB elementwise operators map to Julia dotted operators:
#     f.*g  -> f .* g     (times)        f./g -> f ./ g   (rdivide)
#     f.\g  -> f .\ g     (ldivide)      f.^g -> f .^ g   (power)
#     sin(f) -> sin(f) or sin.(f)
# A dotted expression involving any Chebfun object is evaluated eagerly, one
# operation at a time (no fusion), exactly as MATLAB evaluates it.  Each
# component implements the named MATLAB methods (times, rdivide, ldivide,
# power, plus, minus, uminus, gt, ...) for its types.

struct ChebStyle <: Broadcast.BroadcastStyle end

"""Types participating in eager Chebfun broadcasting.  Components may add
their types with `chebbroadcastable(::Type{MyType}) = true`."""
chebbroadcastable(::Type) = false
chebbroadcastable(::Type{<:OneFun}) = true
chebbroadcastable(::Type{<:Fun}) = true
chebbroadcastable(::Type{ChebFun}) = true
chebbroadcastable(::Type{Quasimatrix}) = true

Base.BroadcastStyle(::Type{T}) where {T<:Union{OneFun,Fun,ChebFun,Quasimatrix}} = ChebStyle()
Base.BroadcastStyle(s::ChebStyle, ::Broadcast.BroadcastStyle) = s
Base.broadcastable(f::Union{OneFun,Fun,ChebFun,Quasimatrix}) = f

# Nested broadcasts of plain arrays (e.g. `1im .* w .* f` with w a Vector)
# arrive as lazy Broadcasted objects: materialize them first.
_cb_materialize(x::Broadcast.Broadcasted) = Broadcast.materialize(x)
_cb_materialize(x) = x
Base.broadcasted(::ChebStyle, op, args...) = chebbroadcast(op, map(_cb_materialize, args)...)

# Binary arithmetic.
chebbroadcast(::typeof(*), a, b) = times(a, b)
chebbroadcast(::typeof(/), a, b) = rdivide(a, b)
chebbroadcast(::typeof(\), a, b) = ldivide(a, b)
chebbroadcast(::typeof(^), a, b) = power(a, b)
chebbroadcast(::typeof(+), a, b) = plus(a, b)
chebbroadcast(::typeof(-), a, b) = minus(a, b)
chebbroadcast(::typeof(+), a) = a
chebbroadcast(::typeof(-), a) = uminus(a)
chebbroadcast(::typeof(Base.literal_pow), ::typeof(^), a, ::Val{p}) where {p} = power(a, p)
# `f .^ 2` lowers to broadcasted(literal_pow, Ref(^), f, Ref(Val(2))): unwrap.
chebbroadcast(::typeof(Base.literal_pow), r::Base.RefValue, a, v::Base.RefValue) =
    chebbroadcast(Base.literal_pow, r[], a, v[])
# n-ary + and * (e.g. a .+ b .+ c is nested, but a .* b .* c may be n-ary).
chebbroadcast(::typeof(*), a, b, c, rest...) = chebbroadcast(*, times(a, b), c, rest...)
chebbroadcast(::typeof(+), a, b, c, rest...) = chebbroadcast(+, plus(a, b), c, rest...)
# Comparisons / logic (MATLAB gt, lt, ge, le, eq, ne, and, or, not).
chebbroadcast(::typeof(>), a, b) = gt(a, b)
chebbroadcast(::typeof(<), a, b) = lt(a, b)
chebbroadcast(::typeof(>=), a, b) = ge(a, b)
chebbroadcast(::typeof(<=), a, b) = le(a, b)
chebbroadcast(::typeof(==), a, b) = eq(a, b)
chebbroadcast(::typeof(!=), a, b) = ne(a, b)
chebbroadcast(::typeof(&), a, b) = and(a, b)
chebbroadcast(::typeof(|), a, b) = or(a, b)
chebbroadcast(::typeof(!), a) = not(a)

# Unary or n-ary functions: call the method defined for the Chebfun type if it
# exists (sin(f), exp(f), max(f, g), ...), otherwise compose.
function chebbroadcast(op, args...)
    if applicable(op, args...)
        return op(args...)
    end
    if length(args) == 1
        return compose(args[1], op)
    elseif length(args) == 2
        return compose(args[1], op, args[2])
    end
    cheb_error("CHEBFUN:broadcast:unsupported",
               "Unsupported broadcast of $(op) over Chebfun objects.")
end

# Fallback names (each component adds methods).
function times end
function rdivide end
function ldivide end
function power end
function plus end
function minus end
function uminus end
function gt end
function lt end
function ge end
function le end
function eq end
function ne end
function and end
function or end
function not end
function compose end
function feval end
