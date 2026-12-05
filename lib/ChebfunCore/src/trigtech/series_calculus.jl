_trigtech_modes(n) = (1-_trigtech_mid(n)):(n-_trigtech_mid(n))
_trigtech_has_nyquist(c) = iseven(size(c, 1)) && any(col -> !iszero(first(col)), eachcol(c))

# The legacy derivative intentionally leaves the Nyquist row in place.
function _trigtech_diff_coefficients(c::AbstractVecOrMat{T}, k) where {T}
    mode_factor = (im * real(T)(pi)) .* collect(_trigtech_modes(size(c, 1)))
    out = similar(c, typeof(zero(T) * one(eltype(mode_factor))))
    out .= c .* mode_factor .^ k
    return out
end

function _trigtech_result(f, c, budget=_execution_budget(ExecutionOptions()))
    return _trigtech_from_data(c, _trigtech_copy_kind(f.kind), nothing,
                               f.ishappy, nothing, nothing, budget)
end

"""
    diff(f::FourierSeries, k=1)

Differentiate each mode of the period-two expansion. An odd derivative
splits any nonzero even-length Nyquist cosine into two modes. Order zero
returns the original series.
"""
function diff(f::FourierSeries, k::Integer=1)
    k >= 0 || throw(ArgumentError("derivative order must be nonnegative"))
    (k == 0 || isempty(f)) && return f
    c = f.coeffs
    n = length(f)
    if isodd(k) && _trigtech_has_nyquist(c)
        c = _trigtech_resize(c, n+1)
    end
    return _trigtech_result(f, _trigtech_diff_coefficients(c, k))
end

function _trigtech_mean_check(c, scale, ::Type{R}) where {R}
    return abs(c) > R(10) * scale * eps(R)
end

"""
    cumsum(f::FourierSeries)

Compute the periodic primitive anchored at `-1`. Reject a mean larger
than ten machine epsilons times the sample scale of its component.
"""
function cumsum(f::FourierSeries{R}) where {R}
    isempty(f) && return f
    mid = _trigtech_mid(length(f))
    for j in axes(f.coeffs, 2)
        μ = f.coeffs[mid, j]
        _trigtech_mean_check(μ, _trigtech_scale_at(f, j), R) &&
            throw(DomainError(μ, "a periodic primitive requires a zero mean"))
    end
    n = length(f)
    expand = _trigtech_has_nyquist(f.coeffs)
    c = expand ? _trigtech_resize(f.coeffs, n+1) : copy(f.coeffs)
    mid = _trigtech_mid(size(c, 1))
    for col in eachcol(c)
        col[mid] = 0
        @inbounds for k in _trigtech_modes(length(col))
            iszero(k) || (col[mid+k] /= complex(zero(R), R(pi) * k))
        end
        col[mid] = -_trigtech_at(-one(R), col)
    end
    return _trigtech_result(f, c)
end

function _trigtech_integral(f::FourierSeries{R}, j) where {R}
    T = eltype(f)
    isempty(f) && return zero(T)
    z = 2f.coeffs[_trigtech_mid(length(f)), j]
    return _trigtech_project(z, f.kind, j, T, R)
end

"""Integrate the expansion over `[-1, 1]` using its constant mode."""
sum(f::FourierSeries{R,C}) where {R,C<:Vector} = _trigtech_integral(f, 1)
sum(f::FourierSeries{R,C}) where {R,C<:Matrix} =
    eltype(f)[_trigtech_integral(f, j) for j in 1:ncomponents(f)]

function _trigtech_coefficient_norm(c)
    n = size(c, 1)
    scale = sqrt(real(eltype(c))(2))
    if iseven(n)
        return hypot(norm(view(c, 1, :)), scale * norm(view(c, 2:n, :)))
    end
    return scale * norm(c)
end

"""Return the continuous 2-norm on the real interval, including column projection."""
function norm(f::FourierSeries{R}, p::Real=2) where {R}
    p == 2 || throw(ArgumentError("only the continuous 2-norm is defined for Fourier series"))
    isempty(f) && return zero(R)
    f.kind === Val(false) && return _trigtech_coefficient_norm(f.coeffs)
    result = zero(R)
    for (j, col) in enumerate(eachcol(f.coeffs))
        c = _trigtech_projected_column(col, _trigtech_realcol(f.kind, j))
        result = hypot(result, _trigtech_coefficient_norm(c))
    end
    return result
end
