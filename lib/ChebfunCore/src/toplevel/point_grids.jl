export ChebyshevGrid, LegendreGrid, JacobiGrid, QuadratureOptions,
    nodes, quadrature, barycentric_weights, angles, differentiation_matrix

const _POINTS_INTERVAL = (-1.0, 1.0)

_point_grids_legacy_output(nargout, x, w, v) =
    nargout <= 1 ? x : (x, w, v)[1:min(nargout, 3)]

@enum _QuadratureMethod _QUAD_AUTO _QUAD_DEFAULT _QUAD_GW _QUAD_REC _QUAD_ASY
const _QUADRATURE_METHODS = ("auto", "default", "gw", "rec", "asy")

"""
    QuadratureOptions(; method=:auto)

Select the default quadrature kernel or a ported method (`:gw`, `:rec`,
`:asy`). `:default` follows the explicit MATLAB selector.
"""
struct QuadratureOptions
    method::_QuadratureMethod
    function QuadratureOptions(; method::Symbol = :auto)
        index = findfirst(==(lowercase(String(method))), _QUADRATURE_METHODS)
        index === nothing && throw(ArgumentError("unknown quadrature method: $method"))
        return new(_QuadratureMethod(index - 1))
    end
end

_point_grids_interval(d::Tuple{Real,Real}) = promote(float(d[1]), float(d[2]))

"""
    ChebyshevGrid{K}(interval=(-1.0, 1.0))

A first- or second-kind Chebyshev grid. Its unweighted quadrature is
Fejér's first rule (K = 1) or Clenshaw–Curtis (K = 2).
"""
struct ChebyshevGrid{K,R<:AbstractFloat}
    interval::Tuple{R,R}
    function ChebyshevGrid{K,R}(interval::Tuple{Real,Real}) where {K,R<:AbstractFloat}
        K in (1, 2) || throw(ArgumentError("expected Chebyshev kind 1 or 2"))
        return new{K,R}(interval)
    end
end
function ChebyshevGrid{K}(interval::Tuple{Real,Real} = _POINTS_INTERVAL) where {K}
    d = _point_grids_interval(interval)
    return ChebyshevGrid{K,typeof(d[1])}(d)
end

"""    LegendreGrid(interval=(-1.0, 1.0))

An increasing Gauss–Legendre grid on the given interval.
"""
struct LegendreGrid{R<:AbstractFloat}
    interval::Tuple{R,R}
end
LegendreGrid(interval::Tuple{Real,Real} = _POINTS_INTERVAL) =
    LegendreGrid(_point_grids_interval(interval)...)
LegendreGrid(a::R, b::R) where {R<:AbstractFloat} = LegendreGrid{R}((a, b))

"""    JacobiGrid(alpha, beta, interval=(-1.0, 1.0))

A Gauss–Jacobi grid for the weight `(b-x)^alpha * (x-a)^beta` on
`interval = (a,b)`. The four pairs of exponents ±½ give weighted
Gauss–Chebyshev rules. General rules use double-precision kernels with
the interval map evaluated in the grid's precision. Near the integrability
boundary, the recurrence uses extra precision to resolve the endpoint
distance before rounding the nodes and weights.
"""
struct JacobiGrid{R<:AbstractFloat}
    alpha::R
    beta::R
    interval::Tuple{R,R}
    function JacobiGrid(alpha::R, beta::R, interval::Tuple{R,R}) where {R<:AbstractFloat}
        min(alpha, beta) > -1 || throw(DomainError((alpha, beta), "expected exponents greater than -1"))
        return new{R}(alpha, beta, interval)
    end
end
function JacobiGrid(alpha::Real, beta::Real, interval::Tuple{Real,Real} =
        (oftype(float(alpha), -1), oftype(float(beta), 1)))
    a, b, lo, hi = promote(float(alpha), float(beta), float(interval[1]), float(interval[2]))
    return JacobiGrid(a, b, (lo, hi))
end

function _point_grids_count(n::Integer)
    n >= 0 || throw(DomainError(n, "expected a nonnegative point count"))
    return Int(n)
end

# The Legendre and unweighted Chebyshev base kernels use double precision.
# Convert once before applying the interval map in its declared precision.
_point_grids_cast(::Type{R}, v::Vector{R}) where {R} = v
_point_grids_cast(::Type{R}, v::AbstractVector) where {R} = Vector{R}(v)

function _point_grids_barycentric(x::Vector{R}, w::Vector{R}) where {R<:AbstractFloat}
    v = similar(x)
    scale = zero(R)
    @inbounds for i in eachindex(x, w)
        magnitude = sqrt(w[i] * (1 - x[i]) * (1 + x[i]))
        v[i] = isodd(i) ? magnitude : -magnitude
        scale = max(scale, magnitude)
    end
    v ./= scale
    return v
end

# FastGaussQuadrature 1.3.0 ranges qualified in test_quadrature_backends.jl.
# Retain the small-rule recurrence for the rank-deficient QR tolerance.
# The Legendre backend's branch above 850,000 misses the moment gate.
_legpts_backend_qualified(n::Int) = 21 <= n <= 850_000
_jacpts_backend_qualified(n::Int, a::Float64, b::Float64) =
    3 <= n <= 100 && -0.75 <= a <= 1.5 && -0.75 <= b <= 1.5 &&
    !(abs(a) == abs(b) == 0.5)
_jacpts_backend_qualified(::Int, ::Real, ::Real) = false
