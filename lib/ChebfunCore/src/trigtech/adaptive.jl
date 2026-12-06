"""
    approximate(FourierSeries, op; options, context, value_type, execution)

Approximate a periodic function on `[-1, 1]`. A pointwise callback may return
one number or a tuple or array of components. A `VecOp` may return a vector
of scalar samples or a points-by-components matrix. The first batch selects
the layout and, unless `value_type` is set, whether the samples are real or
complex. Later batches must retain the layout and be convertible to that
value type. `options` determines the coordinate precision unless `value_type`
specifies a precision.

A full grid includes both endpoints and averages their values for the
periodic endpoint sample. Set `options.fixed_length` to interpolate at a
particular length. A zero-length fit is empty and happy. Adaptive fits
support nested refinement and resampling, and the standard, classic and
plateau convergence checks. Sample tests probe two more points before
accepting convergence.

A custom refinement is called as `refinement(op, previous_values, options)`
with `nothing` for the first batch and returns `(values, give_up)`. A custom
convergence test is called as `convergence(coeffs, values, context, options)`
and returns `(happy, cutoff)` or `(happy, cutoff, epslevel)`.
"""
function approximate(F::Type{FourierSeries}, op::O; value_type=nothing,
                     options::ApproximationOptions=_chebtech_approximation_defaults(F, value_type),
                     context=nothing, execution::ExecutionOptions=ExecutionOptions()) where {O}
    R = _chebtech_point_precision(options, value_type)
    R <: _ChebReal || throw(ArgumentError("Fourier construction requires Float32 or Float64 precision"))
    o = _chebtech_approximation_precision(options, R)
    o.min_samples >= 1 && o.max_length >= 1 ||
        throw(ArgumentError("min_samples and max_length must be positive"))
    o.fixed_length === nothing || o.fixed_length >= 0 ||
        throw(ArgumentError("fixed_length must be nonnegative"))
    scales = context === nothing ? ConstructionContext(R) :
        ConstructionContext(R; hscale=context.hscale, vscale=context.vscale)
    return _trigtech_approximate(op, o, scales, value_type, _trigtech_execution(execution))
end

function _trigtech_approximate(op::O, options, context, value_type, policy) where {O}
    values, give_up = _trigtech_initial_fit(op, options, value_type)
    return _trigtech_finish_fit(op, values, give_up, options, context, policy)
end

# MATLAB refinement uses the top-level grid. Fixed-length interpolation
# uses the class grid. They round differently even on power-of-two grids.
_trigtech_fit_nodes(n, ::Type{Float64}) = trigpts(n)
_trigtech_fit_nodes(n, ::Type{Float32}) = _trigtech_nodes(n, Float32)
_trigtech_fit_nodes(::_ChebtechLegacySampler, n, values) = _trigtech_fit_nodes(n, Float64)
_trigtech_fit_nodes(::_ChebtechNativeSampler, n, values) = _trigtech_fit_nodes(n, real(eltype(values)))

function _trigtech_average_ends(values::AbstractVecOrMat{T}, ::Type{U}=T) where {T,U}
    rows = size(values, 1) - 1
    result = similar(values, U, max(0, rows), Base.tail(size(values))...)
    for (dest, src) in zip(eachcol(result), eachcol(values))
        copyto!(dest, 1, src, 1, length(dest))
        isempty(dest) || (dest[1] = real(U)(0.5) * (src[1] + src[end]))
    end
    return result
end

function _trigtech_full_samples(sample::S, x::Vector{R}) where {S,R}
    push!(x, one(R))
    return _trigtech_average_ends(sample(x))
end

function _trigtech_resampling_length(n, min_samples)
    if n == 0
        return 2.0^ceil(log2(min_samples - 1))
    end
    pow = log2(n)
    return pow == floor(pow) && pow > 5 ? 3 * 2.0^(pow - 1) : 2.0^(floor(pow) + 1)
end

function _trigtech_refine_grid(sample::S, values, mode, min_samples, max_length) where {S}
    n = isempty(values) ? 0 : size(values, 1)
    if n == 0 || mode === _ResamplingRefinement
        m = _trigtech_resampling_length(n, min_samples)
        m > max_length && return values, true
        x = _trigtech_fit_nodes(sample, Int(m), values)
        return _trigtech_full_samples(sample, x), false
    end
    m = 2n
    m > max_length && return values, true
    x = _trigtech_fit_nodes(sample, m, values)
    next = sample(x[2:2:m])
    return _trigtech_interleave(sample, values, next, m), false
end

_trigtech_nested_storage(::_ChebtechNativeSampler, values, next, n) =
    similar(values, n, Base.tail(size(values))...)
_trigtech_nested_storage(::_ChebtechLegacySampler, values, next, n) =
    Matrix{promote_type(eltype(values), eltype(next))}(undef, n, size(values, 2))

function _trigtech_interleave(sample, values, next, n)
    result = _trigtech_nested_storage(sample, values, next, n)
    _tomat(result)[1:2:n, :] = _tomat(values)
    _tomat(result)[2:2:n, :] = _tomat(next)
    return result
end

function _trigtech_initial_fit(op::O, o::ApproximationOptions{R}, value_type) where {O,R}
    fixed = o.fixed_length
    if fixed !== nothing || o.refinement isa _ApproximationMode
        n = if fixed !== nothing
            fixed
        elseif o.min_samples == 1
            1
        else
            Int(min(o.max_length, _trigtech_resampling_length(0, o.min_samples)))
        end
        sample = x -> _chebtech_native_sample(op, x, R, value_type)
        x = fixed === nothing ? _trigtech_fit_nodes(n, R) : _trigtech_nodes(n, R)
        return n == 0 ? (sample(x), false) : (_trigtech_full_samples(sample, x), false)
    end
    raw, give_up = o.refinement(op, nothing, o)
    if give_up && raw === nothing
        T = value_type === nothing ? R : value_type
        return T[], true
    end
    size(raw, 1) <= o.max_length || throw(DimensionMismatch("custom refinement exceeded max_length"))
    return _chebtech_batch_samples(raw, size(raw, 1), R, value_type), give_up
end

Base.@nospecializeinfer function _trigtech_finish_fit(@nospecialize(op), values::C, give_up,
                                                       o::ApproximationOptions{R}, context,
                                                       policy) where {C<:AbstractVecOrMat,R}
    running_scale = _chebtech_initial_scale(context.vscale, size(values, 2))
    if o.fixed_length !== nothing
        c = _trigtech_transform(values, Val(true), policy)
        return _trigtech_from_data(c, _trigtech_value_kind(values), values, true, nothing, nothing, policy)
    elseif give_up || isempty(values)
        empty_values = similar(values, 0, Base.tail(size(values))...)
        c = _trigtech_transform(empty_values, Val(true), policy)
        return _trigtech_from_data(c, _trigtech_value_kind(empty_values), empty_values, false,
                                  nothing, nothing, policy)
    end
    sample = _ChebtechNativeSampler{Any,C}(op, similar(values, 0, Base.tail(size(values))...))
    rtol = _chebtech_fit_rtol(o.rtol, size(values, 2))
    sample_scale = similar(rtol)
    paired, envelope = R[], R[]
    while true
        all(isfinite, values) || _trigtech_nonfinite_sample()
        _chebtech_fit_scales!(fill!(sample_scale, zero(R)), values, false)
        running_scale .= max.(running_scale, sample_scale)
        coeffs = _trigtech_transform(values, Val(true), policy)
        happy, cutoff, tol = _trigtech_convergence_check(coeffs, values, context.hscale,
            running_scale, sample_scale, rtol, o, paired, envelope)
        kind = _trigtech_value_kind(values)
        if happy && o.sample_test
            happy = _trigtech_native_sample_test(sample, coeffs, kind, values, sample_scale, rtol, policy)
        end
        if happy
            0 <= cutoff <= size(coeffs, 1) || throw(ArgumentError("invalid Fourier convergence cutoff"))
            coeffs = _trigtech_resize(coeffs, cutoff::Int)
        else
            refined, give_up = o.refinement isa _ApproximationMode ?
                _trigtech_refine_grid(sample, values, o.refinement, o.min_samples, o.max_length) :
                _chebtech_refine_custom(sample, values, o)
            if !give_up
                values = refined::C
                continue
            end
        end
        if tol !== nothing && !all(x -> isfinite(x) && x >= 0, tol)
            tol = nothing
        end
        return _trigtech_from_data(coeffs, kind, nothing, happy,
            _chebtech_fit_metadata(values, sample_scale), _chebtech_fit_metadata(values, tol), policy)
    end
end

_trigtech_nonfinite_sample() = cheb_error("CHEBFUN:TRIGTECH:populate:isNan",
    "Cannot handle functions that evaluate to Inf or NaN.")

_trigtech_probe_points(::Type{R}) where {R} = R[-0.357998918959666, 0.036785641195074]

function _trigtech_native_sample_test(sample, c, kind, values, sample_scale, rtol::Vector{R}, policy) where {R}
    x = _trigtech_probe_points(R)
    estimate = _trigtech_from_data(c, kind, nothing, false,
                                  _chebtech_fit_metadata(values, sample_scale), nothing, policy)
    predicted = Matrix{eltype(estimate)}(undef, length(x), size(c, 2))
    _trigtech_evaluate!(predicted, x, estimate, nothing, R, policy)
    observed = _tomat(sample(x))
    scale = maximum(sample_scale)
    for j in axes(predicted, 2)
        err = mmax(abs(observed[1, j] - predicted[1, j]), abs(observed[2, j] - predicted[2, j]))
        err <= sqrt(mmax(rtol[j], eps(R))) * scale || return false
    end
    return true
end

function _trigtech_convergence_check(c, values, hscale::R, scale, sample_scale,
                                     rtol, o, paired, envelope) where {R}
    mode = o.convergence
    if mode === _StandardConvergence
        _trigtech_check_standard_nan(c)
        tol = rtol .* scale ./ sample_scale
        happy, cutoff = _trigtech_standard_cutoff(c, tol, paired, envelope)
        return happy, cutoff, tol
    elseif mode === _ClassicConvergence || mode === _PlateauConvergence
        n = size(c, 1)
        n < 2 && return false, n, nothing
        all(iszero, scale) && return true, 1, nothing
        any(isinf, scale) && return false, n, nothing
        _trigtech_check_classic_nan(c)
        vscl = transpose(map(v -> iszero(v) ? eps(R) : v, scale))
        x = _trigtech_nodes(n, R)
        happy, cutoff, tol = _trigtech_classic_tail(_tomat(c), _tomat(values), x, n,
            hscale, vscl, transpose(rtol))
        return happy, cutoff, vec(tol)
    elseif mode === _StrictConvergence || mode === _LooseConvergence
        _trigtech_unsupported_convergence(mode)
    end
    context = ConstructionContext(R; hscale, vscale=_chebtech_fit_metadata(values, scale))
    result = mode(c, values, context, o)
    happy, cutoff = result
    tol = length(result) == 2 ? nothing : _chebtech_initial_scale(
        _chebtech_option_tol(R, result[3]), size(c, 2))
    return happy, Int(cutoff), tol
end

function _trigtech_unsupported_convergence(mode)
    if mode === _StrictConvergence
        cheb_error("CHEBFUN:TRIGTECH:happinessCheck:strictCheck",
                   "Strict check not implemented for TRIGTECH.  Please use classic check.")
    end
    cheb_error("CHEBFUN:TRIGTECH:happinessCheck:looseCheck",
               "Loose check not implemented for TRIGTECH.  Please use classic check.")
end

_trigtech_nan_magnitude(v) = isnan(v) && isnan(abs(v))

function _trigtech_check_standard_nan(c)
    found = size(c, 1) == 1 ? any(_trigtech_nan_magnitude, c) :
        size(c, 2) > 0 && all(col -> any(_trigtech_nan_magnitude, col), eachcol(c))
    found && cheb_error("CHEBFUN:TRIGTECH:standardCheck:nanEval", "Function returned NaN when evaluated.")
    return nothing
end

function _trigtech_check_classic_nan(c)
    any(isnan, c) && cheb_error("CHEBFUN:FUN:classicCheck:NaNeval", "Function returned NaN when evaluated.")
    return nothing
end

function _trigtech_standard_cutoff(c, tol, paired::Vector{R}, envelope::Vector{R}) where {R}
    n = size(c, 1)
    npaired = 2 * fld(n, 2) + 1
    resize!(paired, npaired)
    resize!(envelope, npaired)
    cutoff = 0
    size(c, 2) > 0 || throw(ArgumentError("expected at least one Fourier component"))
    for (j, col) in enumerate(eachcol(c))
        _trigtech_pair_magnitudes!(paired, col, n)
        k = _chebtech_chop_index(paired, tol[j], envelope, R)
        k < n || return false, npaired
        cutoff = max(cutoff, k ÷ 2)
    end
    return true, 2cutoff + 1
end

function _trigtech_pair_magnitudes!(paired, col, n)
    mid = fld(n, 2) + 1
    paired[1] = abs(col[mid])
    @inbounds for k in 1:fld(n - 1, 2)
        paired[2k] = paired[2k+1] = abs(col[mid-k]) + abs(col[mid+k])
    end
    if iseven(n)
        paired[n] = paired[n+1] = abs(col[1])
    end
    return paired
end

function _trigtech_classic_tail(c, values, x::AbstractVector{R}, n, hscale, vscl, epslevel;
                                legacy=false) where {R}
    nc = fld(n, 2) + 1
    cf = Matrix{R}(undef, nc, size(c, 2))
    mid = nc
    for j in axes(c, 2)
        cf[nc, j] = abs(c[mid, j])
        for k in 1:fld(n - 1, 2)
            cf[nc-k, j] = abs(c[mid-k, j]) + abs(c[mid+k, j])
        end
        iseven(n) && (cf[1, j] = abs(c[1, j]))
    end
    ac = cf ./ vscl
    test_length, tol = _trigtech_classic_requirements(values, x, nc, hscale, vscl, epslevel)
    all(mmax(ac[1:test_length, :]) .< tol) || return false, nc, tol

    first_large = findfirst(vec(any(ac .>= tol; dims=2)))
    first_large === nothing && return true, 1, tol
    tloc = first_large - 1
    t = fill(R(0.25) * eps(R), 1, size(ac, 2))
    ac = ac[1:tloc, :]
    for k in axes(ac, 1)
        small = vec(ac[k:k, :] .< t)
        ac[k, small] = t[1, small]
        large = vec(ac[k:k, :] .>= t)
        t[1, large] = ac[k, large]
    end
    score = mlog(R(1e3) .* (tol ./ ac)) ./ (nc .- (1:tloc))
    sub = score[3:tloc, :]
    # MATLAB's default dimension changes on a one-row matrix.
    chop = if legacy && size(sub, 1) == 1
        mfindmax(vec(sub))[2]
    else
        minimum(mfindmax(view(sub, :, j))[2] for j in axes(sub, 2))
    end
    return true, 2 * (nc - chop - 2) - 1, tol
end

function _trigtech_classic_requirements(values, x::AbstractVector{R}, n, hscale, vscl, epslevel) where {R}
    min_prec = R(1e-4)
    test_length = min(n, max(3, Int(mround((n - 1) / 8))))
    tail_err = min(eps(R) * test_length, min_prec)
    dy = Base.diff(values; dims=1)
    dx = Base.diff(x)
    grad = mmax(abs.(dy ./ dx))
    cond_est = mmin(eps.(hscale) ./ vscl .* grad, min_prec)
    return test_length, mmax(mmax(epslevel, cond_est), tail_err)
end
