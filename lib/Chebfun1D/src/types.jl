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

for T in (:DeltaFun, :ChebFun)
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

for T in (:SingFun, :Mapping, :BndFun, :UnbndFun, :DeltaFun, :ChebFun)
    @eval Base.copy(f::$T) = shallowcopy(f)
end
Base.copy(q::Quasimatrix) = Quasimatrix(copy(q.columns))
