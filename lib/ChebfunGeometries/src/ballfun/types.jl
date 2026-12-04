# Type definitions of the ballfun component (@ballfun, @ballfunv).  Included
# before all component code.

"""
    NumArr3

Numeric 3D arrays stored in BALLFUN objects: `Array{Float64,3}` or
`Array{ComplexF64,3}` (complex data with zero imaginary part is narrowed to
real, as MATLAB does after arithmetic).
"""
const NumArr3 = Union{Array{Float64,3},Array{ComplexF64,3}}

"""
    BallFun

Port of the MATLAB @ballfun class: a function on the unit ball represented by
a tensor of Chebyshev--Fourier--Fourier coefficients of its "doubled-up"
version in the intrinsic spherical coordinates (r, lambda, theta) in
[-1,1] x [-pi,pi] x [-pi,pi].

Fields (as in MATLAB):

* `coeffs`: m x n x p array of Chebyshev (r) -- Fourier (lambda) -- Fourier
  (theta) coefficients,
* `isReal`: whether the BALLFUN represents a real-valued function,
* `domain`: `[0, 1, -pi, pi, 0, pi]` (empty for BALLFUNs made from
  coefficients, as in MATLAB).

The MATLAB-style constructor is `ballfun(...)`; `BallFun()` is the empty
BALLFUN.
"""
mutable struct BallFun
    coeffs::NumArr3
    isReal::Bool
    domain::Vector{Float64}
    BallFun(c, isReal, dom) = new(_ballfun_arr3(c), _ballfun_bool(isReal), _ballfun_dom(dom))
    BallFun() = new(zeros(0, 0, 0), false, Float64[])
end

"""
    BallFunv

Port of the MATLAB @ballfunv class: a vector field of three BALLFUN
components (Vx, Vy, Vz) in Cartesian coordinates.  The MATLAB-style
constructor is `ballfunv(...)`; `BallFunv()` is the empty BALLFUNV.
"""
mutable struct BallFunv
    comp::Vector{BallFun}
    BallFunv(c) = new(collect(BallFun, c))
    BallFunv() = new(BallFun[])
end

# Normalisation of assigned field values (MATLAB stores whatever is assigned).
_ballfun_arr3(c::Number) = narrowreal(fill(_tofloat(c), 1, 1, 1))
_ballfun_arr3(c::AbstractVector) = narrowreal(reshape(_tofloatarr(c), :, 1, 1))
_ballfun_arr3(c::AbstractMatrix) = narrowreal(reshape(_tofloatarr(c), size(c, 1), size(c, 2), 1))
_ballfun_arr3(c::AbstractArray{T,3}) where {T} = narrowreal(_tofloatarr(c))
_ballfun_arr3(c::SparseArrays.AbstractSparseMatrix) = _ballfun_arr3(Matrix(c))
_ballfun_arr3(::Nothing) = zeros(0, 0, 0)
function _ballfun_arr3(c::AbstractArray)
    isempty(c) && return zeros(0, 0, 0)
    ndims(c) > 3 && size(c)[4:end] != ntuple(_ -> 1, ndims(c) - 3) &&
        cheb_error("CHEBFUN:BALLFUN:coeffs", "Coefficients must be a 3D array.")
    return _ballfun_arr3(reshape(c, size(c, 1), size(c, 2), size(c, 3)))
end
_ballfun_bool(b::Bool) = b
_ballfun_bool(b::Number) = b != 0
_ballfun_bool(b::AbstractArray) = isempty(b) ? false : all(x -> x != 0, b)
_ballfun_bool(::Nothing) = false
_ballfun_dom(::Nothing) = Float64[]
_ballfun_dom(d) = Float64.(vec([d;]))

function Base.setproperty!(f::BallFun, k::Symbol, v)
    if k === :coeffs
        return setfield!(f, k, _ballfun_arr3(v))
    elseif k === :isReal
        return setfield!(f, k, _ballfun_bool(v))
    elseif k === :domain
        return setfield!(f, k, _ballfun_dom(v))
    end
    return setfield!(f, k, convert(fieldtype(BallFun, k), v))
end

Base.copy(f::BallFun) = shallowcopy(f)
Base.copy(f::BallFunv) = BallFunv(copy(f.comp))
