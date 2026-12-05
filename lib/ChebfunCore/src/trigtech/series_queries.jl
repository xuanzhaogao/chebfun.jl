# As in TrigTech, use a first-kind Chebyshev interpolant before finding
# real roots. Evaluate the native expansion in double precision throughout.
function _trigtech_chebyshev_column(c, project::Bool)
    samples = VecOp(x -> [_trigtech_at(t, c) for t in x])
    if project
        return approximate(Chebyshev1, VecOp(x -> real.(samples(x))); value_type=Float64)
    end
    return approximate(Chebyshev1, samples; value_type=ComplexF64)
end

function _trigtech_series_roots(f, j)
    c = view(f.coeffs, :, j)
    isempty(c) && return Float64[]
    all(iszero, c) && return [0.0]
    mid = _trigtech_mid(length(c))
    all(i -> i == mid || iszero(c[i]), eachindex(c)) && return Float64[]
    return roots(_trigtech_chebyshev_column(c, _trigtech_realcol(f.kind, j)))::Vector{Float64}
end

"""
    roots(f::FourierSeries)

Return sorted real roots on `[-1, 1]` using a Chebyshev interpolant.
A zero component yields `[0.0]` and a nonzero constant yields no roots.
"""
roots(f::FourierSeries{R,C}; execution::ExecutionOptions=ExecutionOptions()) where {R,C<:Vector} =
    _trigtech_series_roots(f, 1)
function roots(f::FourierSeries{R,C}; execution::ExecutionOptions=ExecutionOptions()) where {R,C<:Matrix}
    budget = _execution_budget(execution)
    if budget <= 1 || ncomponents(f) < 4 || length(f) < 17 || BLAS.get_num_threads() != 1
        return Vector{Float64}[_trigtech_series_roots(f, j) for j in 1:ncomponents(f)]
    end
    # Perform the periodic-to-Chebyshev fits on the caller before entering
    # the root workers. Those fits use adaptive transforms.
    columns = Vector{Union{Vector{Float64},Vector{ComplexF64}}}(undef, ncomponents(f))
    for (j, col) in enumerate(eachcol(f.coeffs))
        columns[j] = _trigtech_chebyshev_column(col, _trigtech_realcol(f.kind, j)).coeffs
    end
    return _chebtech_root_columns(columns, maximum(length, columns), budget)
end

function _trigtech_extrema_column(c)
    isempty(c) && throw(ArgumentError("extrema require a nonempty Fourier series"))
    g = _trigtech_chebyshev_column(c, true)
    return _chebtech_native_extrema(g)::NTuple{4,Float64}
end

function _trigtech_extrema(f::FourierSeries{R,C}) where {R,C<:Vector}
    isreal(f) || throw(DomainError(f, "extrema require a real-valued Fourier series"))
    return _trigtech_extrema_column(f.coeffs)
end

function _trigtech_extrema(f::FourierSeries{R,C}) where {R,C<:Matrix}
    isreal(f) || throw(DomainError(f, "extrema require a real-valued Fourier series"))
    m = ncomponents(f)
    lo, hi = Vector{Float64}(undef, m), Vector{Float64}(undef, m)
    xmin, xmax = similar(lo), similar(hi)
    for (j, col) in enumerate(eachcol(f.coeffs))
        lo[j], hi[j], xmin[j], xmax[j] = _trigtech_extrema_column(col)
    end
    return lo, hi, xmin, xmax
end

"""Return the global minimum and maximum of each real-valued component."""
function extrema(f::FourierSeries)
    lo, hi, _, _ = _trigtech_extrema(f)
    return lo, hi
end
minimum(f::FourierSeries) = first(extrema(f))
maximum(f::FourierSeries) = last(extrema(f))
function findmin(f::FourierSeries)
    lo, _, x, _ = _trigtech_extrema(f)
    return lo, x
end
function findmax(f::FourierSeries)
    _, hi, _, x = _trigtech_extrema(f)
    return hi, x
end
