# Type definitions of the spherefun component (@spherefun, @spherefunv).
# Included before all component code.

"""
    SphereFun

Port of the MATLAB @spherefun class: a function on the unit sphere,
represented in `doubled-up' spherical coordinates (lambda, theta) in
[-pi, pi] x [-pi, pi] as a low rank sum of outer products of periodic
univariate functions with BMC (block-mirror-centrosymmetric) structure:

    f(lambda, theta) = cols(theta) * diag(1 ./ pivotValues) * rows(lambda).'

Fields (those of SEPARABLEAPPROX plus):

* `idxPlus`, `idxMinus`: the indices of the "plus" (even) and "minus" (odd)
  pieces of the rank-1 terms;
* `nonZeroPoles`: true if the function is nonzero at the poles (then the
  first term carries the pole values).

The MATLAB-style constructor is `spherefun(...)`; `SphereFun()` is the empty
SPHEREFUN (domain [-pi, pi] x [0, pi]).
"""
mutable struct SphereFun <: SeparableApprox
    cols::ChebFun
    rows::ChebFun
    pivotValues::NumVec
    pivotLocations::Matrix{Float64}
    domain::Vector{Float64}
    idxPlus::Vector{Int}
    idxMinus::Vector{Int}
    nonZeroPoles::Bool
    SphereFun(cols, rows, piv, pivloc, dom, idxPlus, idxMinus, nzp) =
        new(_sa_tochebfun_sph(cols), _sa_tochebfun_sph(rows), _sa_pivvec(piv),
            _sa_pivlocs(pivloc), Float64.(vec([dom;])), _spherefun_idxvec(idxPlus),
            _spherefun_idxvec(idxMinus), Bool(nzp != 0))
    SphereFun() = new(ChebFun(), ChebFun(), Float64[], zeros(0, 0), [-pi, pi, 0.0, pi],
                      Int[], Int[], false)
end

# MATLAB index vectors (idxPlus, idxMinus) as Vector{Int}.
_spherefun_idxvec(v::Nothing) = Int[]
_spherefun_idxvec(v::Number) = Int[Int(v)]
_spherefun_idxvec(v::AbstractArray) = Int[Int(x) for x in vec(v)]

# Column/row slices: a CHEBFUN (MATLAB `f.cols = []` gives the empty CHEBFUN).
_sa_tochebfun_sph(v::ChebFun) = v
_sa_tochebfun_sph(::Nothing) = ChebFun()
_sa_tochebfun_sph(v::AbstractArray) = isempty(v) ? ChebFun() : convert(ChebFun, v)
_sa_tochebfun_sph(v) = convert(ChebFun, v)

function Base.setproperty!(f::SphereFun, k::Symbol, v)
    if k === :pivotValues
        return setfield!(f, k, _sa_pivvec(v))
    elseif k === :pivotLocations
        return setfield!(f, k, _sa_pivlocs(v))
    elseif k === :domain
        return setfield!(f, k, Float64.(vec([v;])))
    elseif k === :cols || k === :rows
        return setfield!(f, k, _sa_tochebfun_sph(v))
    elseif k === :idxPlus || k === :idxMinus
        return setfield!(f, k, _spherefun_idxvec(v))
    elseif k === :nonZeroPoles
        return setfield!(f, k, Bool(v != 0))
    end
    return setfield!(f, k, convert(fieldtype(SphereFun, k), v))
end

"""
    SphereFunv

Port of the MATLAB @spherefunv class: a vector of three SPHEREFUN objects
(a vector-valued function on the unit sphere, components in Cartesian
coordinates).  The MATLAB-style constructor is `spherefunv(...)`;
`SphereFunv()` is the empty SPHEREFUNV.
"""
mutable struct SphereFunv
    components::Vector{Any}
    isTransposed::Bool
    SphereFunv(c, t::Union{Bool,Integer}) = new(collect(Any, c), Bool(t))
    SphereFunv() = new(Any[], false)
end

Base.copy(f::SphereFun) = shallowcopy(f)
Base.copy(f::SphereFunv) = shallowcopy(f)
