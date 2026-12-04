# Type definitions of the diskfun component (@diskfun, @diskfunv).  Included
# before all component code (after the chebfun2 types, so that `DiskFun` can
# subtype `SeparableApprox`).

"""
    DiskFun

Port of the MATLAB @diskfun class: a low rank approximation of a function on
the unit disk in doubled-up polar coordinates (theta, r),
-pi <= theta <= pi, -1 <= r <= 1:

    f(theta, r) = cols(r) * diag(1 ./ pivotValues) * rows(theta).'

The column slices `cols` are CHEBFUNs on [-1, 1] (even or odd in r), the
row slices `rows` periodic (trig) CHEBFUNs on [-pi, pi] (pi-periodic or
pi-antiperiodic).  Fields (in addition to those of SEPARABLEAPPROX):

* `idxPlus`: indices of the even / pi-periodic terms,
* `idxMinus`: indices of the odd / pi-antiperiodic terms,
* `nonZeroPoles`: true if the function is nonzero at the origin (the first
  term then carries the value at the origin).

`domain` is always [-pi, pi, 0, 1].  The MATLAB-style constructor is
`diskfun(...)`; `DiskFun()` is the empty DISKFUN.
"""
mutable struct DiskFun <: SeparableApprox
    cols::ChebFun
    rows::ChebFun
    pivotValues::NumVec
    pivotLocations::Matrix{Float64}
    domain::Vector{Float64}
    idxPlus::Vector{Int}
    idxMinus::Vector{Int}
    nonZeroPoles::Bool
    DiskFun(cols, rows, piv, pivloc, dom, idxPlus = Int[], idxMinus = Int[], nzp = false) =
        new(_diskfun_tochebfun(cols), _diskfun_tochebfun(rows), _sa_pivvec(piv),
            _sa_pivlocs(pivloc), Float64.(vec([dom;])), _diskfun_idxvec(idxPlus),
            _diskfun_idxvec(idxMinus), _diskfun_tobool(nzp))
    DiskFun() = new(ChebFun(), ChebFun(), Float64[], zeros(0, 0), [-pi, pi, 0.0, 1.0],
                    Int[], Int[], false)
end

# Normalisation of assigned field values (MATLAB stores whatever is assigned).
_diskfun_idxvec(v::Nothing) = Int[]
_diskfun_idxvec(v::Number) = Int[Int(v)]
_diskfun_idxvec(v::AbstractArray) = isempty(v) ? Int[] : Int[Int(x) for x in vec(v)]
_diskfun_tobool(v::Bool) = v
_diskfun_tobool(v::Number) = v != 0
_diskfun_tobool(v::AbstractArray) = !isempty(v) && all(!=(0), v)
_diskfun_tochebfun(v) = (v === nothing || (v isa AbstractArray && isempty(v))) ?
    ChebFun() : _sa_tochebfun(v)

function Base.setproperty!(f::DiskFun, k::Symbol, v)
    if k === :pivotValues
        return setfield!(f, k, _sa_pivvec(v))
    elseif k === :pivotLocations
        return setfield!(f, k, _sa_pivlocs(v))
    elseif k === :domain
        return setfield!(f, k, Float64.(vec([v;])))
    elseif k === :cols || k === :rows
        return setfield!(f, k, _diskfun_tochebfun(v))
    elseif k === :idxPlus || k === :idxMinus
        return setfield!(f, k, _diskfun_idxvec(v))
    elseif k === :nonZeroPoles
        return setfield!(f, k, _diskfun_tobool(v))
    end
    return setfield!(f, k, convert(fieldtype(DiskFun, k), v))
end

"""
    DiskFunv

Port of the MATLAB @diskfunv class: a vector-valued function on the unit
disk with two DISKFUN components.  The MATLAB-style constructor is
`diskfunv(...)`; `DiskFunv()` is the empty DISKFUNV.
"""
mutable struct DiskFunv
    components::Vector{Any}
    isTransposed::Bool
    domain::Vector{Float64}
    nComponents::Int
    DiskFunv(c, t::Union{Bool,Integer}, dom, n::Integer) =
        new(collect(Any, c), Bool(t), Float64.(vec([dom;])), Int(n))
    DiskFunv() = new(Any[], false, Float64[], 0)
end

Base.copy(f::DiskFun) = shallowcopy(f)
Base.copy(F::DiskFunv) = DiskFunv(copy(F.components), F.isTransposed, F.domain, F.nComponents)
