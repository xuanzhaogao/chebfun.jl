# Core type definitions (all components may refer to these in signatures).
#
# Naming: MATLAB class `foo` -> Julia type `Foo` in CamelCase with compound
# words capitalised (chebtech2 -> ChebTech2, bndfun -> BndFun,
# chebfun -> ChebFun).  The MATLAB *constructor* with MATLAB semantics is the
# lowercase function of the MATLAB name (chebtech2(op, data, pref),
# bndfun(op, data, pref), chebfun(op, dom, ...)); the CamelCase type
# constructor is the raw field constructor.

const NumMat = Union{Matrix{Float64},Matrix{ComplexF64}}

# --------------------------------------------------------------- onefun ------
abstract type OneFun end
abstract type SmoothFun <: OneFun end
abstract type ChebTech <: SmoothFun end

"""Chebyshev technology on 1st-kind points (port of @chebtech1)."""
mutable struct ChebTech1 <: ChebTech
    coeffs::NumMat     # n x m Chebyshev coefficients (column k = k-th column fn)
    ishappy::Bool
    ChebTech1(c, ishappy::Bool = true) = new(floatmat(c), ishappy)
    ChebTech1() = new(zeros(0, 0), false)
end

"""Chebyshev technology on 2nd-kind points (port of @chebtech2)."""
mutable struct ChebTech2 <: ChebTech
    coeffs::NumMat
    ishappy::Bool
    ChebTech2(c, ishappy::Bool = true) = new(floatmat(c), ishappy)
    ChebTech2() = new(zeros(0, 0), false)
end

"""Trigonometric (Fourier) technology (port of @trigtech)."""
mutable struct TrigTech <: SmoothFun
    values::NumMat
    coeffs::NumMat
    ishappy::Bool
    isReal::Vector{Bool}
    TrigTech(values, coeffs, ishappy::Bool, isReal) =
        new(floatmat(values), floatmat(coeffs), ishappy, collect(Bool, vec([isReal;])))
    TrigTech() = new(zeros(0, 0), zeros(0, 0), false, Bool[])
end

# Field assignment normalises numeric data (vectors -> n x 1 matrices,
# integers -> Float64, complex with zero imaginary part -> real), so ported
# MATLAB code such as `f.coeffs = c` works for any numeric c.
const _NUMMAT_FIELDS = (:coeffs, :values, :pointValues, :deltaMag)
for T in (:ChebTech1, :ChebTech2, :TrigTech)
    @eval function Base.setproperty!(f::$T, k::Symbol, v)
        if k in _NUMMAT_FIELDS
            return setfield!(f, k, floatmat(v))
        elseif k === :domain || k === :deltaLoc
            return setfield!(f, k, Float64.(vec([v;])))
        elseif k === :isReal
            return setfield!(f, k, collect(Bool, vec([v;])))
        end
        return setfield!(f, k, convert(fieldtype($T, k), v))
    end
end
"""
    shallowcopy(obj)

Copy a mutable object field by field (arrays are shared, not copied).  Use at
the start of any ported method that assigns fields of an argument, to keep
MATLAB value semantics:  `f = copy(f); f.coeffs = ...`.
"""
@generated function shallowcopy(x::T) where {T}
    Expr(:new, T, (:(getfield(x, $i)) for i in 1:fieldcount(T))...)
end
for T in (:ChebTech1, :ChebTech2, :TrigTech)
    @eval Base.copy(f::$T) = shallowcopy(f)
end

# ------------------------------------------------- op evaluation helpers -----
"""
    VecOp(f)

Wrap a function `f` that is *vectorised*: `f(x::Vector)` returns a vector (or
an n x m matrix for array-valued functions).  Plain Julia functions passed to
constructors are instead evaluated pointwise (`f.(x)`).
"""
struct VecOp{F,S} <: Function
    f::F
    sample::S

    function VecOp{F}(f) where {F}
        op = convert(F, f)
        sample = _vecop_typed_closure(op)
        return new{F,typeof(sample)}(op, sample)
    end
    VecOp(f::F) where {F} = VecOp{F}(f)
end
(v::VecOp{F,Nothing})(x) where {F} = v.f(x)
(v::VecOp)(x) = v.sample(x)

# Julia 1.11 widens a captured type to DataType, losing the shape of a
# broadcast that uses it as a conversion function. Preserve it as Type{T}
# when each field of the anonymous closure has its own type parameter.
@generated function _vecop_typed_closure(f::F) where {F}
    F <: Function && !ismutabletype(F) && startswith(String(nameof(F)), "#") &&
        DataType in fieldtypes(F) || return :(nothing)
    wrapper = Base.typename(F).wrapper
    signature = Base.unwrap_unionall(wrapper)
    signature.types == signature.parameters || return :(nothing)
    fields = [:(getfield(f, $i)) for i in 1:fieldcount(F)]
    params = [fieldtype(F, i) === DataType ? :(Type{$(fields[i])}) : fieldtype(F, i)
              for i in eachindex(fields)]
    return Expr(:new, :($wrapper{$(params...)}), fields...)
end

"""
    ValsCoeffs(values, coeffs)

Replacement for the MATLAB cell input `{values, coeffs}` accepted by tech
constructors (e.g. `chebtech2({[], c})` -> `chebtech2(ValsCoeffs(nothing, c))`).
"""
struct ValsCoeffs
    values::Any
    coeffs::Any
end
