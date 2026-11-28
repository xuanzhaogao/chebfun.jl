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

"""Functions with endpoint singularities (port of @singfun)."""
mutable struct SingFun <: OneFun
    smoothPart::Union{Nothing,SmoothFun}
    exponents::Vector{Float64}       # [left, right]
end

# ------------------------------------------------------------------ fun ------
abstract type Fun end
abstract type ClassicFun <: Fun end

"""Map between [-1,1] and a domain (port of @mapping). For/Der/Inv are
callables that work on scalars and (via broadcasting) on arrays."""
mutable struct Mapping
    For::Any
    Der::Any
    Inv::Any
end

"""Function on a bounded interval (port of @bndfun)."""
mutable struct BndFun <: ClassicFun
    domain::Vector{Float64}
    mapping::Union{Nothing,Mapping}
    onefun::Union{Nothing,OneFun}
end

"""Function on an unbounded interval (port of @unbndfun)."""
mutable struct UnbndFun <: ClassicFun
    domain::Vector{Float64}
    mapping::Union{Nothing,Mapping}
    onefun::Union{Nothing,OneFun}
end

"""Classical function plus delta functions (port of @deltafun)."""
mutable struct DeltaFun <: Fun
    funPart::Union{Nothing,ClassicFun}
    deltaMag::NumMat      # M x N  (M = derivative order + 1, N = #locations)
    deltaLoc::Vector{Float64}   # 1 x N (stored as a vector)
    DeltaFun(funPart, deltaMag, deltaLoc) =
        new(funPart, floatmat(deltaMag), Float64.(vec([deltaLoc;])))
    DeltaFun() = new(nothing, zeros(0, 0), Float64[])
end

# -------------------------------------------------------------- chebfun ------
"""
    ChebFun

Port of the MATLAB @chebfun class (a single, possibly array-valued, column or
row chebfun).  Fields as in MATLAB: `domain` (breakpoints), `funs` (one Fun per
interval), `pointValues` ((K+1) x m values at the breakpoints) and
`isTransposed`.  A MATLAB "quasimatrix" (array of chebfun objects) is a
`Quasimatrix`.
"""
mutable struct ChebFun
    domain::Vector{Float64}
    funs::Vector{Fun}
    pointValues::NumMat
    isTransposed::Bool
    ChebFun(domain, funs, pointValues, isTransposed::Bool = false) =
        new(Float64.(vec([domain;])), convert(Vector{Fun}, collect(funs)),
            floatmat(pointValues), isTransposed)
    ChebFun() = new(Float64[], Fun[], zeros(0, 0), false)
end

"""
    Quasimatrix

An array of ChebFun objects (MATLAB `chebfun` array with numel > 1).  Each
column is a scalar-valued ChebFun; all share the same orientation.
"""
mutable struct Quasimatrix
    columns::Vector{ChebFun}
end

const AbstractChebfun = Union{ChebFun,Quasimatrix}

# Field assignment normalises numeric data (vectors -> n x 1 matrices,
# integers -> Float64, complex with zero imaginary part -> real), so ported
# MATLAB code such as `f.coeffs = c` works for any numeric c.
const _NUMMAT_FIELDS = (:coeffs, :values, :pointValues, :deltaMag)
for T in (:ChebTech1, :ChebTech2, :TrigTech, :DeltaFun, :ChebFun)
    @eval function Base.setproperty!(f::$T, k::Symbol, v)
        if k in _NUMMAT_FIELDS
            return setfield!(f, k, floatmat(v))
        elseif k === :domain || k === :deltaLoc
            return setfield!(f, k, Float64.(vec([v;])))
        elseif k === :isReal
            return setfield!(f, k, collect(Bool, vec([v;])))
        elseif k === :funs
            return setfield!(f, k, convert(Vector{Fun}, collect(v)))
        end
        return setfield!(f, k, convert(fieldtype($T, k), v))
    end
end
for T in (:BndFun, :UnbndFun)
    @eval function Base.setproperty!(f::$T, k::Symbol, v)
        if k === :domain
            return setfield!(f, k, Float64.(vec([v;])))
        end
        return setfield!(f, k, convert(fieldtype($T, k), v))
    end
end
function Base.setproperty!(f::SingFun, k::Symbol, v)
    k === :exponents && return setfield!(f, k, Float64.(vec([v;])))
    return setfield!(f, k, convert(fieldtype(SingFun, k), v))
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
for T in (:ChebTech1, :ChebTech2, :TrigTech, :SingFun, :Mapping, :BndFun,
          :UnbndFun, :DeltaFun, :ChebFun)
    @eval Base.copy(f::$T) = shallowcopy(f)
end
Base.copy(q::Quasimatrix) = Quasimatrix(copy(q.columns))

# ------------------------------------------------- op evaluation helpers -----
"""
    VecOp(f)

Wrap a function `f` that is *vectorised*: `f(x::Vector)` returns a vector (or
an n x m matrix for array-valued functions).  Plain Julia functions passed to
constructors are instead evaluated pointwise (`f.(x)`).
"""
struct VecOp{F} <: Function
    f::F
end
(v::VecOp)(x) = v.f(x)

"""
    ValsCoeffs(values, coeffs)

Replacement for the MATLAB cell input `{values, coeffs}` accepted by tech
constructors (e.g. `chebtech2({[], c})` -> `chebtech2(ValsCoeffs(nothing, c))`).
"""
struct ValsCoeffs
    values::Any
    coeffs::Any
end
