function _chebtech_series_roots(c)
    # A coefficient scale is sufficient here because the colleague and
    # subdivision problems are homogeneous. Do not use caller metadata.
    T = promote_type(eltype(c), Float64)
    scale = maximum(x -> abs(T(x)), c; init=0.0)
    return _chebtech_real_roots(c, scale)
end

"""
    roots(f::Union{Chebyshev1,Chebyshev2})

Find the sorted real roots on `[-1, 1]` by recursive subdivision and
colleague matrices in double precision. Return one vector for a scalar
series and a vector of root vectors for a component series. A zero
component has root `0.0` and a nonzero constant has no roots.
"""
roots(f::_ChebyshevSeries{T,C}; execution::ExecutionOptions=ExecutionOptions()) where {T,C<:Vector} =
    _chebtech_series_roots(f.coeffs)
roots(f::_ChebyshevSeries{T,C}; execution::ExecutionOptions=ExecutionOptions()) where {T,C<:Matrix} =
    _chebtech_root_columns(eachcol(f.coeffs), length(f), _execution_budget(execution))

# Root subdivision for these degrees needs no new FFT plans after the shared
# subdivision matrices are ready. Run the independent LAPACK calls in tasks
# only when the caller's BLAS is already single-threaded.
function _chebtech_root_columns(columns, degree, budget)
    m = length(columns)
    chunks = 33 <= degree <= 513 && m >= 4 && BLAS.get_num_threads() == 1 ? min(m, budget) : 1
    if chunks <= 1
        return Vector{Float64}[_chebtech_series_roots(c) for c in columns]
    end
    degree > 50 && _chebtech_root_matrices()
    result = Vector{Vector{Float64}}(undef, m)
    @sync for j in 1:chunks
        cols = (fld((j-1)*m, chunks)+1):fld(j*m, chunks)
        Threads.@spawn _chebtech_root_chunk!(result, columns, cols)
    end
    return result
end

function _chebtech_root_chunk!(result, columns, cols)
    for j in cols
        result[j] = _chebtech_series_roots(columns[j])
    end
    return result
end

_chebtech_native_real_coefficients(c::AbstractArray{Float64}) = c
_chebtech_native_real_coefficients(c::AbstractArray{Float32}) = Float64.(c)
function _chebtech_native_real_coefficients(c::AbstractArray{<:Complex})
    all(isreal, c) || throw(DomainError(c, "extrema require a real-valued Chebyshev series"))
    return map(z -> Float64(real(z)), c)
end

function _chebtech_native_extrema_column(tech, c, xpts)
    dc = length(c) <= 1 ? c : _computeDerCoeffs(c)
    r = length(c) <= 1 ? Float64[] : _chebtech_series_roots(dc)
    vals, pos = _chebtech_extrema_column(tech, c, r, xpts, false)
    return (vals[1], vals[2], pos[1], pos[2])::NTuple{4,Float64}
end

function _chebtech_native_extrema(f::_ChebyshevSeries{T,C}) where {T,C<:Vector}
    tech = _chebtech_series_tech(_chebtech_family(f))
    c = _chebtech_native_real_coefficients(f.coeffs)
    return _chebtech_native_extrema_column(tech, c, chebpts(tech, length(f)))
end

function _chebtech_native_extrema(f::_ChebyshevSeries{T,C}) where {T,C<:Matrix}
    tech = _chebtech_series_tech(_chebtech_family(f))
    c = _chebtech_native_real_coefficients(f.coeffs)
    m = ncomponents(f)
    lo, hi = Vector{Float64}(undef, m), Vector{Float64}(undef, m)
    xmin, xmax = similar(lo), similar(hi)
    xpts = chebpts(tech, length(f))
    for j in 1:m
        lo[j], hi[j], xmin[j], xmax[j] = _chebtech_native_extrema_column(tech, view(c, :, j), xpts)
    end
    return lo, hi, xmin, xmax
end

"""
    extrema(f::Union{Chebyshev1,Chebyshev2})

Global minimum and maximum of a real-valued Chebyshev series on
`[-1, 1]`, using the endpoints and real roots of its derivative.
Find extrema in double precision. Return two numbers for a scalar
series or two component vectors for an array-valued series.
An empty component raises `ArgumentError`. A series with zero
components yields two empty vectors.
"""
function Base.extrema(f::_ChebyshevSeries)
    lo, hi, _, _ = _chebtech_native_extrema(f)
    return lo, hi
end

Base.minimum(f::_ChebyshevSeries) = first(extrema(f))
Base.maximum(f::_ChebyshevSeries) = last(extrema(f))

"""Return the global minimum and its coordinate for each component."""
function Base.findmin(f::_ChebyshevSeries)
    lo, _, xmin, _ = _chebtech_native_extrema(f)
    return lo, xmin
end

"""Return the global maximum and its coordinate for each component."""
function Base.findmax(f::_ChebyshevSeries)
    _, hi, _, xmax = _chebtech_native_extrema(f)
    return hi, xmax
end
