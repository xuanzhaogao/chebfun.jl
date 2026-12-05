"""
    diff(f::Union{Chebyshev1,Chebyshev2}, k=1)

Differentiate the Chebyshev series `k` times by the coefficient recurrence.
Order zero returns the original series.
"""
function diff(f::_ChebyshevSeries, k::Integer=1)
    k >= 0 || throw(ArgumentError("derivative order must be nonnegative"))
    (k == 0 || isempty(f.coeffs)) && return f
    c = _chebtech_differentiate(f.coeffs, k)
    return _chebtech_series_from_data(_chebtech_family(f), c, nothing, f.ishappy,
                                     nothing, nothing, _execution_budget(ExecutionOptions()))
end

"""
    sum(f::Union{Chebyshev1,Chebyshev2})

Integrate the series over `[-1, 1]` using the exact Chebyshev moments.
Return a number for scalar output or a vector of component integrals.
"""
sum(f::_ChebyshevSeries) = _chebtech_integral(f.coeffs)

"""
    cumsum(f::Union{Chebyshev1,Chebyshev2})

Compute a primitive with value zero at `-1`. Preserve the family's
coefficient precision and scalar or component layout.
"""
function cumsum(f::_ChebyshevSeries)
    isempty(f.coeffs) && return f
    budget = _execution_budget(ExecutionOptions())
    c = _chebtech_primitive_coefficients(f.coeffs)
    _chebtech_anchor_primitive!(c)
    return _chebtech_series_from_data(_chebtech_family(f), c, nothing, f.ishappy,
                                     nothing, nothing, budget)
end

function _chebtech_anchor_primitive!(c::AbstractVecOrMat{T}) where {T}
    @inbounds for col in eachcol(c)
        value = zero(T)
        for j in 2:length(col)
            value += iseven(j) ? col[j] : -col[j]
        end
        col[1] = value
    end
    return c
end

# Use the second-kind round trip from @chebtech/simplify.m to create the
# roundoff plateau used by standardChop. Retain the original coefficients.
function _chebtech_simplified_coefficients(c::AbstractVecOrMat{T};
                                          budget=1, tol=eps(real(T)), bound_tail=false) where {T}
    isempty(c) && return c
    n = size(c, 1)
    padded = _chebtech_pad_coefficients(c, max(17, Int(mround(1.25n + 5))))
    samples = _chebtech_series_transform(Chebyshev2, padded, Val(false), budget)
    noisy = _chebtech_series_transform(Chebyshev2, samples, Val(true), budget)
    work = Vector{real(T)}(undef, size(noisy, 1))
    cutoff = 1
    for (j, col) in enumerate(eachcol(noisy))
        threshold = tol isa Number ? tol : tol[j]
        cutoff = max(cutoff, _chebtech_chop_index(col, threshold, work, real(T)))
    end
    cutoff >= n && return c
    if bound_tail
        # On [-1,1], |T_k| <= 1. Limit the uniform truncation error in
        # each original coefficient column to roundoff at its largest mode.
        for col in eachcol(c)
            scale = maximum(abs, col)
            isfinite(scale) || return c
            bound = Float64(eps(real(T))) * scale
            tail = 0.0
            for j in n:-1:cutoff+1
                tail += abs(col[j])
                if tail > bound
                    cutoff = j
                    break
                end
            end
        end
        cutoff == n && return c
    end
    return c[1:cutoff, ntuple(_ -> Colon(), ndims(c)-1)...]
end

function _chebtech_pad_coefficients(c::AbstractVecOrMat{T}, n::Int) where {T}
    padded = zeros(T, n, Base.tail(size(c))...)
    for (out, col) in zip(eachcol(padded), eachcol(c))
        copyto!(out, 1, col, 1, length(col))
    end
    return padded
end

"""
    norm(f::Union{Chebyshev1,Chebyshev2}, p=2)

Return the continuous 2-norm on `[-1, 1]`, integrating the sum of squared
component magnitudes. Only order two is defined.
"""
function norm(f::_ChebyshevSeries, p::Real=2)
    p == 2 || throw(ArgumentError("only the continuous 2-norm is defined for Chebyshev series"))
    return _chebtech_norm(_chebtech_family(f), f.coeffs, _execution_budget(ExecutionOptions()))
end

function norm(f::ChebTech, p::Real=2)
    p == 2 || throw(ArgumentError("only the continuous 2-norm is defined for Chebyshev technologies"))
    return _chebtech_norm(_chebtech_native_family(typeof(f)), f.coeffs, 1)
end

function _chebtech_norm(F, c::AbstractVecOrMat{T}, budget) where {T}
    R = real(T)
    isempty(c) && return zero(R)
    n = size(c, 1)
    n == 1 && return sqrt(R(2)) * norm(c)
    # Squaring raises the degree to at most 2n-2. Use enough nodes to
    # integrate that polynomial, retaining the signs of the sample weights.
    m = 2n - 1
    padded = _chebtech_pad_coefficients(c, m)
    values = _chebtech_series_transform(F, padded, Val(false), budget)
    weights = quadwts(_chebtech_series_tech(F), m)
    any(isnan, values) && return R(NaN)
    scale = maximum(abs, values)
    (iszero(scale) || isinf(scale)) && return scale
    total = zero(R)
    correction = zero(R)
    @inbounds for col in eachcol(values), i in 1:m
        term = R(weights[i]) * abs2(col[i] / scale) - correction
        updated = total + term
        correction = (updated - total) - term
        total = updated
    end
    return scale * sqrt(total)
end
