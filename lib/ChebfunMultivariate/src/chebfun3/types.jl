# Types of the chebfun3 component: @chebfun3, @chebfun3v, @chebfun3t.

"""
    NumTensor

Numeric data of a 3D tensor (`Array{Float64,3}` or `Array{ComplexF64,3}`).
"""
const NumTensor = Union{Array{Float64,3},Array{ComplexF64,3}}

"""
    ChebFun3

Port of the MATLAB class `chebfun3`: a function on a cuboid
`[a,b] x [c,d] x [e,g]` in Tucker format,
`f(x,y,z) = core x_1 cols(x) x_2 rows(y) x_3 tubes(z)`.

Fields (as in MATLAB):
* `cols`, `rows`, `tubes`: array-valued `ChebFun`s (mode-1, -2, -3 fibers);
* `core`: the discrete core tensor (r1 x r2 x r3, always a 3D array);
* `domain`: `[a, b, c, d, e, g]`.

`ChebFun3()` is the empty chebfun3.  Use the constructor `chebfun3(...)`.
"""
mutable struct ChebFun3
    cols::ChebFun
    rows::ChebFun
    tubes::ChebFun
    core::NumTensor
    domain::Vector{Float64}
    ChebFun3(cols, rows, tubes, core, domain) =
        new(cols, rows, tubes, _c3tensor(core), Float64.(vec([domain;])))
    ChebFun3() = new(ChebFun(), ChebFun(), ChebFun(), zeros(0, 0, 0), Float64[])
end

"""
    ChebFun3v

Port of the MATLAB class `chebfun3v`: a vector of two or three `ChebFun3`
objects (`components`), possibly transposed.
"""
mutable struct ChebFun3v
    components::Vector{ChebFun3}
    nComponents::Int
    isTransposed::Bool
    ChebFun3v(components, nComponents, isTransposed) =
        new(convert(Vector{ChebFun3}, collect(components)), Int(nComponents),
            Bool(isTransposed != 0))
    ChebFun3v() = new(ChebFun3[], 0, false)
end

"""
    ChebFun3t

Port of the MATLAB class `chebfun3t`: a function on a cuboid represented by a
full tensor of Chebyshev (or Fourier) coefficients.
"""
mutable struct ChebFun3t
    coeffs::NumTensor
    vscale::Float64
    domain::Vector{Float64}
    ChebFun3t(coeffs, vscale, domain) =
        new(_c3tensor(coeffs), Float64(vscale), Float64.(vec([domain;])))
    ChebFun3t() = new(zeros(0, 0, 0), 0.0, Float64[])
end

# Normalise numeric data to a 3D tensor (MATLAB arrays have trailing
# singleton dimensions).
_c3tensor(x::Number) = _c3narrow(fill(_tofloat(x), 1, 1, 1))
_c3tensor(x::AbstractVector) = _c3narrow(reshape(_tofloatarr(x), :, 1, 1))
_c3tensor(x::AbstractMatrix) = _c3narrow(reshape(_tofloatarr(x), size(x, 1), size(x, 2), 1))
_c3tensor(x::AbstractArray{<:Any,3}) = _c3narrow(_tofloatarr(x))
function _c3tensor(x::AbstractArray)
    sz = size(x)
    all(==(1), sz[4:end]) || cheb_error("CHEBFUN:CHEBFUN3:tensor", "Not a 3D tensor.")
    return _c3narrow(reshape(_tofloatarr(x), sz[1], sz[2], sz[3]))
end
_c3tensor(::Nothing) = zeros(0, 0, 0)
_c3narrow(x::Array{Float64,3}) = x
_c3narrow(x::Array{ComplexF64,3}) = all(v -> imag(v) == 0, x) ? real(x) : x

for T in (:ChebFun3, :ChebFun3t)
    @eval function Base.setproperty!(f::$T, k::Symbol, v)
        if k === :core || k === :coeffs
            return setfield!(f, k, _c3tensor(v))
        elseif k === :domain
            return setfield!(f, k, Float64.(vec([v;])))
        end
        return setfield!(f, k, convert(fieldtype($T, k), v))
    end
end
function Base.setproperty!(f::ChebFun3v, k::Symbol, v)
    if k === :components
        return setfield!(f, k, convert(Vector{ChebFun3}, collect(v)))
    elseif k === :isTransposed
        return setfield!(f, k, Bool(v != 0))
    end
    return setfield!(f, k, convert(fieldtype(ChebFun3v, k), v))
end

Base.copy(f::ChebFun3) = shallowcopy(f)
Base.copy(f::ChebFun3t) = shallowcopy(f)
Base.copy(f::ChebFun3v) = ChebFun3v(copy(f.components), f.nComponents, f.isTransposed)
