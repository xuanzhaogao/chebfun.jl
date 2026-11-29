# Port of @chebdouble: a worker class for PDE15S.  A CHEBDOUBLE holds the
# values of a function on a Chebyshev (2nd-kind) grid, its domain and its
# differential order, and acts as a CHEBFUN for the operations used in a PDE
# right-hand side.  The methods that are not overridden by @trigdouble
# (src/chebfun/core/trigdouble.jl) are also defined for TrigDouble.

const _ChebDoubleLike = Union{ChebDouble,TrigDouble}

"""
    u = chebdouble(vals[, dom])

Port of the CHEBDOUBLE constructor: values `vals` on the 2nd-kind Chebyshev
grid of `dom` (default [-1, 1]).
"""
chebdouble(vals, dom = [-1.0, 1.0]) = ChebDouble(vals, Float64.(collect(dom)), 0)

Base.copy(u::ChebDouble) = ChebDouble(u.values, copy(u.domain), u.diffOrder)

const _CHEBDOUBLE_D = Ref{Vector{Any}}(Any[])

"""
    diff(u::ChebDouble, k = 1)

Port of chebdouble/diff: the k-th derivative by Chebyshev differentiation
matrices (`chebcolloc2.diffmat`).
"""
function Base.diff(u::ChebDouble, k::Integer = 1)
    D = _CHEBDOUBLE_D[]
    N = length(u.values)
    if isempty(D) || length(D) < k || !isassigned(D, k) || size(D[k], 1) != N
        if length(D) < k
            resize!(D, k)
        end
        D[k] = chebcolloc2_diffmat(N, k)   # Diffmat
    end
    c = 2 / (u.domain[end] - u.domain[1])
    u = copy(u)
    u.values = mpower(c, k) .* (D[k] * u.values)
    u.diffOrder = u.diffOrder + k
    return u
end

const _CHEBDOUBLE_W = Dict{Int,Any}()

"""
    sum(u::ChebDouble[, a, b])

Port of chebdouble/sum: the integral of `u` (over [a, b] if given; `a` or
`b` may be the vector of grid points for an indefinite integral).
"""
function Base.sum(u::ChebDouble, a = nothing, b = nothing)
    N = length(u.values)
    if a !== nothing && b !== nothing
        x = chebpts(N, u.domain)
        if length(b) > 1
            if !all(b .== x)
                cheb_error("CHEBFUN:CHEBDOUBLE:sum:sumb",
                           "Limits in sum must be scalars or the independent space variable (typically 'x').")
            elseif a < x[1]
                cheb_error("CHEBFUN:CHEBDOUBLE:sum:sumint", "Limits of integration outside of domain.")
            end
            I = cumsum(u)
            return minus(I, feval(I, a))
        elseif length(a) > 1
            if !all(a .== x)
                cheb_error("CHEBFUN:CHEBDOUBLE:sum:suma",
                           "Limits in sum must be scalars or the independent space variable (typically 'x').")
            elseif b > x[end]
                cheb_error("CHEBFUN:CHEBDOUBLE:sum:sumint", "Limits of integration outside of domain.")
            end
            I = cumsum(u)
            return minus(feval(I, b), I)
        elseif a != x[1] || b != x[end]
            if a < x[1] || b > x[end]
                cheb_error("CHEBFUN:CHEBDOUBLE:sum:sumint", "Limits of integration outside of domain.")
            end
            I = cumsum(u)
            return feval(I, b) - feval(I, a)
        end
    end
    if N > 5 && haskey(_CHEBDOUBLE_W, N)
    else
        c = (u.domain[end] - u.domain[1]) / 2 # Interval scaling.
        _CHEBDOUBLE_W[N] = c .* permutedims(quadwts(ChebTech2, N))
    end
    return (_CHEBDOUBLE_W[N] * u.values)[1]
end

"""Port of chebdouble/integral (same as `sum`)."""
integral(u::ChebDouble, varargin...) = sum(u, varargin...)

const _CHEBDOUBLE_C = Ref{Any}(nothing)

"""Port of chebdouble/cumsum: indefinite integral by `chebcolloc2.cumsummat`."""
function Base.cumsum(u::ChebDouble)
    N = length(u.values)
    c = (u.domain[end] - u.domain[1]) / 2 # Interval scaling.
    C = _CHEBDOUBLE_C[]
    if C === nothing || size(C, 2) != N
        C = chebcolloc2_cumsummat(N)
        _CHEBDOUBLE_C[] = C
    end
    u = copy(u)
    u.values = c .* (C * u.values)
    u.diffOrder = u.diffOrder - 1
    return u
end

"""
    fred(K, u::ChebDouble)

Port of chebdouble/fred: the Fredholm integral `int K(x, y) u(y) dy`.
"""
function fred(K, u::ChebDouble)
    N = length(u.values)
    X, W = chebpts(N, u.domain; nargout = 2)
    xx = repeat(X, 1, N)
    yy = permutedims(xx)
    u = copy(u)
    u.values = applyelem(K, xx, yy) * (vec(W) .* u.values)
    u.diffOrder = u.diffOrder - 1
    return u
end

"""
    volt(K, u::ChebDouble[, oneVar])

Port of chebdouble/volt: the Volterra integral `int_a^x K(x, y) u(y) dy`.
"""
function volt(K, u::ChebDouble, oneVar = false)
    N = length(u.values)
    c = (u.domain[end] - u.domain[1]) / 2 # Interval scaling.
    C = chebcolloc2_cumsummat(N)
    x = chebpts(N, u.domain)
    if _linop_onevar(oneVar)
        KER = _asmat(K(x))
    else
        X = repeat(x, 1, N)
        Y = permutedims(X)
        KER = applyelem(K, X, Y)
    end
    u = copy(u)
    u.values = (c .* (KER .* C)) * u.values
    u.diffOrder = u.diffOrder - 1
    return u
end

"""Port of chebdouble/feval: barycentric interpolation of the values at `y`."""
function feval(u::ChebDouble, y)
    N = length(u.values)
    x, w, v = chebpts(N, u.domain; nargout = 3)
    out = bary(y isa Number ? [y] : vec(y), u.values, x, v)
    return y isa Number ? out[1] : reshape(out, size(y))
end
(u::ChebDouble)(y::Union{Number,AbstractArray{<:Number}}) = feval(u, y)

# ------------------------------------------- elementwise methods (inherited) --
for f in (:abs, :acos, :acosd, :acosh, :acot, :acotd, :acoth, :acsc, :acscd, :acsch,
          :asec, :asecd, :asech, :asin, :asind, :asinh, :atan, :atand, :atanh,
          :conj, :cos, :cosd, :cosh, :cot, :cotd, :coth, :csc, :cscd, :csch,
          :erf, :erfc, :erfcinv, :erfcx, :erfinv, :exp, :expm1, :imag, :real,
          :sin, :sind, :sinh, :sqrt, :tan, :tand, :tanh)
    @eval function $f(u::_ChebDoubleLike)
        u = copy(u)
        u.values = $f.(u.values)
        return u
    end
end
function heaviside(u::_ChebDoubleLike)
    u = copy(u)
    u.values = map(v -> v > 0 ? 1.0 : (v == 0 ? 0.5 : (isnan(v) ? NaN : 0.0)), u.values)
    return u
end
function Base.sinc(u::_ChebDoubleLike)
    u = copy(u)
    v = sin.(pi .* u.values) ./ (pi .* u.values)
    v[isnan.(v)] .= 1
    u.values = v
    return u
end
for f in (:besseli, :besselj, :besselk, :bessely)
    @eval function $f(nu, u::_ChebDoubleLike, varargin...)
        u = copy(u)
        u.values = $f.(nu, u.values)
        return u
    end
end
function besselh(nu, k, u::_ChebDoubleLike, varargin...)
    u = copy(u)
    u.values = besselh.(nu, k, u.values)
    return u
end
function besselh(nu, u::_ChebDoubleLike)
    u = copy(u)
    u.values = besselh.(nu, u.values)
    return u
end
function Base.adjoint(u::_ChebDoubleLike)
    u = copy(u)
    u.values = adjoint(u.values)
    return u
end
function Base.transpose(u::_ChebDoubleLike)
    u = copy(u)
    u.values = transpose(u.values)
    return u
end
"""Port of chebdouble/double: the values."""
double(u::_ChebDoubleLike) = u.values
"""Port of chebdouble/extractColumns."""
function extractColumns(u::_ChebDoubleLike, k)
    u = copy(u)
    u.values = u.values[:, k]
    return u
end
"""Port of chebdouble/get."""
function get(u::_ChebDoubleLike, prop::Union{AbstractString,Symbol})
    p = String(prop)
    p == "diffOrder" && return u.diffOrder
    p == "domain" && return u.domain
    p == "values" && return u.values
    return nothing
end
Base.isnan(u::_ChebDoubleLike) = isnan.(u.values)
"""Port of chebdouble/length: the number of grid values."""
Base.length(u::_ChebDoubleLike) = size(u.values, 1)
"""Port of chebdouble/mean."""
mean(f::_ChebDoubleLike) = sum(f) / (f.domain[end] - f.domain[1])
"""Port of chebdouble/norm: `sqrt(sum(u.*u))`."""
LinearAlgebra.norm(u::_ChebDoubleLike) = sqrt(sum(times(u, u)))

# --------------------------------------------------------------- arithmetic --
const _CDNum = Union{Number,AbstractArray{<:Number}}

minus(u::_ChebDoubleLike, v::Union{_CDNum,_ChebDoubleLike}) = plus(u, _cd_neg(v))
minus(u::_CDNum, v::_ChebDoubleLike) = plus(u, uminus(v))
_cd_neg(v::_CDNum) = -v
_cd_neg(v) = uminus(v)

function plus(u::_ChebDoubleLike, v::_CDNum)
    u = copy(u)
    u.values = u.values .+ v
    return u
end
function plus(u::_CDNum, v::_ChebDoubleLike)
    v = copy(v)
    v.values = u .+ v.values
    return v
end
function plus(u::_ChebDoubleLike, v::_ChebDoubleLike)
    u = copy(u)
    u.values = u.values .+ v.values
    u.diffOrder = max(u.diffOrder, v.diffOrder)
    return u
end

function times(u::_ChebDoubleLike, v::_CDNum)
    u = copy(u)
    u.values = u.values .* v
    return u
end
function times(u::_CDNum, v::_ChebDoubleLike)
    v = copy(v)
    v.values = u .* v.values
    return v
end
function times(u::_ChebDoubleLike, v::_ChebDoubleLike)
    u = copy(u)
    u.values = u.values .* v.values
    u.diffOrder = max(u.diffOrder, v.diffOrder)
    return u
end
times(u::ChebFun, v::ChebDouble) = times(feval(u, chebpts(length(v), v.domain)), v)
times(u::ChebDouble, v::ChebFun) = times(u, feval(v, chebpts(length(u), u.domain)))

function rdivide(u::_ChebDoubleLike, v::_CDNum)
    u = copy(u)
    u.values = u.values ./ v
    return u
end
function rdivide(u::_CDNum, v::_ChebDoubleLike)
    v = copy(v)
    v.values = u ./ v.values
    return v
end
function rdivide(u::_ChebDoubleLike, v::_ChebDoubleLike)
    u = copy(u)
    u.values = u.values ./ v.values
    u.diffOrder = max(u.diffOrder, v.diffOrder)
    return u
end

function power(u::_ChebDoubleLike, b::_CDNum)
    u = copy(u)
    u.values = mpower(u.values, b)
    return u
end
function power(u::_CDNum, b::_ChebDoubleLike)
    # (MATLAB chebdouble/power: b.values = u.*b.values.)
    b = copy(b)
    b.values = u .* b.values
    return b
end
function power(u::_ChebDoubleLike, b::_ChebDoubleLike)
    u = copy(u)
    u.values = mpower(u.values, b.values)
    u.diffOrder = max(u.diffOrder, b.diffOrder)
    return u
end

function mtimes(u::_ChebDoubleLike, v::_CDNum)
    u = copy(u)
    u.values = u.values * v
    return u
end
function mtimes(u::_CDNum, v::_ChebDoubleLike)
    v = copy(v)
    v.values = u * v.values
    return v
end
function mtimes(u::_ChebDoubleLike, v::_ChebDoubleLike)
    if length(u.values) < 2 || length(v.values) < 2
        u = copy(u)
        u.values = u.values * v.values
        u.diffOrder = max(u.diffOrder, v.diffOrder)
        return u
    end
    cheb_error("CHEBFUN:CHEBDOUBLE:mtimes:dim", "Matrix dimensions must agree.")
end

function mrdivide(u::_ChebDoubleLike, v::_CDNum)
    u = copy(u)
    u.values = u.values / v
    return u
end
function mrdivide(u::_CDNum, v::_ChebDoubleLike)
    v = copy(v)
    v.values = u / v.values
    return v
end
mrdivide(u::_ChebDoubleLike, v::_ChebDoubleLike) =
    cheb_error("CHEBFUN:CHEBDOUBLE:mrdivide:dim", "Matrix dimensions must agree.")

function uminus(u::_ChebDoubleLike)
    u = copy(u)
    u.values = -u.values
    return u
end
uplus(u::_ChebDoubleLike) = u

Base.:+(u::_ChebDoubleLike, v::Union{_CDNum,_ChebDoubleLike}) = plus(u, v)
Base.:+(u::_CDNum, v::_ChebDoubleLike) = plus(u, v)
Base.:-(u::_ChebDoubleLike, v::Union{_CDNum,_ChebDoubleLike}) = minus(u, v)
Base.:-(u::_CDNum, v::_ChebDoubleLike) = minus(u, v)
Base.:-(u::_ChebDoubleLike) = uminus(u)
Base.:+(u::_ChebDoubleLike) = u
Base.:*(u::_ChebDoubleLike, v::Union{_CDNum,_ChebDoubleLike}) = mtimes(u, v)
Base.:*(u::_CDNum, v::_ChebDoubleLike) = mtimes(u, v)
Base.:/(u::_ChebDoubleLike, v::Union{_CDNum,_ChebDoubleLike}) = mrdivide(u, v)
Base.:/(u::_CDNum, v::_ChebDoubleLike) = mrdivide(u, v)
chebbroadcastable(::Type{<:ChebDouble}) = true
Base.BroadcastStyle(::Type{ChebDouble}) = ChebStyle()
Base.broadcastable(u::ChebDouble) = u
