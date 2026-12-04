# Type definitions of the chebfun2 component (@separableApprox, @chebfun2,
# @chebfun2v, @adchebfun2).  Included before all component code.

"""
    SeparableApprox

Abstract class for approximating smooth 2D functions on logically rectangular
domains with low rank approximants (port of @separableApprox):

    f(x,y) = sum_j d_j c_j(y) r_j(x).

Concrete subtypes (`ChebFun2`, and later `SphereFun`, `DiskFun`) are mutable
structs with the fields

* `cols`: column slices C (a ChebFun with one column per slice),
* `rows`: row slices R (a ChebFun with one column per slice),
* `pivotValues`: the pivot values (D = diag(1 ./ pivotValues)),
* `pivotLocations`: k x 2 matrix of pivot locations (x, y),
* `domain`: [a, b, c, d] (rectangle [a, b] x [c, d]).
"""
abstract type SeparableApprox end

const NumVec = Union{Vector{Float64},Vector{ComplexF64}}

"""
    ChebFun2

Port of the MATLAB @chebfun2 class: a low rank approximation
`f(x,y) = cols(y) * diag(1 ./ pivotValues) * rows(x).'` on a rectangle.
The MATLAB-style constructor is `chebfun2(...)`; `ChebFun2()` is the empty
CHEBFUN2.
"""
mutable struct ChebFun2 <: SeparableApprox
    cols::ChebFun
    rows::ChebFun
    pivotValues::NumVec
    pivotLocations::Matrix{Float64}
    domain::Vector{Float64}
    ChebFun2(cols, rows, piv, pivloc, dom) =
        new(cols, rows, _sa_pivvec(piv), _sa_pivlocs(pivloc), Float64.(vec([dom;])))
    ChebFun2() = new(ChebFun(), ChebFun(), Float64[], zeros(0, 0), [-1.0, 1.0, -1.0, 1.0])
end

# Normalisation of assigned field values (MATLAB stores whatever is assigned).
_sa_pivvec(p::Number) = narrowreal(p isa Complex ? ComplexF64[p] : Float64[p])
_sa_pivvec(p::AbstractArray) = vec(floatmat(isempty(p) ? zeros(0, 0) : p))
_sa_pivvec(::Nothing) = Float64[]
_sa_pivlocs(p::AbstractMatrix) = Matrix{Float64}(p)
_sa_pivlocs(p::AbstractVector) = isempty(p) ? zeros(0, 0) : Matrix{Float64}(reshape(p, 1, :))
_sa_pivlocs(::Nothing) = zeros(0, 0)

function Base.setproperty!(f::ChebFun2, k::Symbol, v)
    if k === :pivotValues
        return setfield!(f, k, _sa_pivvec(v))
    elseif k === :pivotLocations
        return setfield!(f, k, _sa_pivlocs(v))
    elseif k === :domain
        return setfield!(f, k, Float64.(vec([v;])))
    elseif k === :cols || k === :rows
        return setfield!(f, k, _sa_tochebfun(v))
    end
    return setfield!(f, k, convert(fieldtype(ChebFun2, k), v))
end

# Column/row slices are ChebFun objects (a quasimatrix is converted to an
# array-valued CHEBFUN).
_sa_tochebfun(v::ChebFun) = v
function _sa_tochebfun(v::Quasimatrix)
    c = quasi2cheb(v)
    c isa ChebFun && return c
    cheb_error("CHEBFUN:SEPARABLEAPPROX:quasimatrix",
               "The columns of the quasimatrix cannot be represented by one array-valued CHEBFUN.")
end
_sa_tochebfun(v) = convert(ChebFun, v)

"""
    ChebFun2v

Port of the MATLAB @chebfun2v class: a vector of 2 or 3 CHEBFUN2 objects.
The MATLAB-style constructor is `chebfun2v(...)`; `ChebFun2v()` is empty.
"""
mutable struct ChebFun2v
    components::Vector{Any}
    nComponents::Int
    isTransposed::Bool
    ChebFun2v(c, n::Integer, t::Union{Bool,Integer}) = new(collect(Any, c), Int(n), Bool(t))
    ChebFun2v() = new(Any[], 0, false)
end

"""
    AdChebFun2

Port of the MATLAB @adchebfun2 class (automatic differentiation for
CHEBFUN2 objects, used by chebop2): `func` is the CHEBFUN2, `jacobian` a
matrix (MATLAB cell array) of derivative coefficients, `domain` the domain.
"""
mutable struct AdChebFun2
    func::Any
    jacobian::Matrix{Any}
    domain::Any
    AdChebFun2(func, jac, dom) = new(func, jac, dom)
    AdChebFun2() = new(ChebFun2(), Matrix{Any}(undef, 0, 0), nothing)
end

for T in (:ChebFun2, :AdChebFun2)
    @eval Base.copy(f::$T) = shallowcopy(f)
end
