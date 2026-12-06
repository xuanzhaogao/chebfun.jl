"""
    ConstructionContext([R=Float64]; hscale=1, vscale=0)

Initial scales used by adaptive Chebyshev construction. The horizontal scale
is shared across components. The vertical scale may be a scalar for all
components or a vector with one entry per component.
"""
struct ConstructionContext{R<:_ChebReal,S<:Union{R,Vector{R}}}
    hscale::R
    vscale::S

    function ConstructionContext(::Type{R}=Float64; hscale=1, vscale=0) where {R<:_ChebReal}
        h = R(hscale)
        isfinite(h) && h >= 0 || throw(ArgumentError("hscale must be finite and nonnegative"))
        scale = _chebtech_option_tol(R, vscale)
        all(>=(0), scale) || throw(ArgumentError("vscale must be nonnegative"))
        return new{R,typeof(scale)}(h, scale)
    end
end

_chebtech_point_precision(o::ApproximationOptions{R}, ::Nothing) where {R} = R
_chebtech_point_precision(o::ApproximationOptions, ::Type{T}) where {T<:_R2RNumber} = real(T)
_chebtech_point_precision(o::ApproximationOptions, T) =
    throw(ArgumentError("value_type must be Float32, Float64, ComplexF32, or ComplexF64"))

_chebtech_approximation_defaults(F, ::Nothing) = ApproximationOptions(F)
_chebtech_approximation_defaults(F, ::Type{T}) where {T<:_R2RNumber} = ApproximationOptions(F, real(T))
_chebtech_approximation_defaults(F, T) =
    throw(ArgumentError("value_type must be Float32, Float64, ComplexF32, or ComplexF64"))

_chebtech_approximation_precision(o::ApproximationOptions{R}, ::Type{R}) where {R} = o
_chebtech_approximation_precision(o::ApproximationOptions, ::Type{R}) where {R} =
    ApproximationOptions(R; rtol=o.rtol, min_samples=o.min_samples, max_length=o.max_length,
        fixed_length=o.fixed_length, extrapolate=o.extrapolate, sample_test=o.sample_test,
        turbo=o.turbo, refinement=o.refinement, convergence=o.convergence)

"""
    approximate(Chebyshev1 | Chebyshev2, op; options, context, value_type, execution)

Approximate a callable on `[-1, 1]` by sampling it on increasingly fine
Chebyshev grids. A pointwise callback may return a number or flat components
(a tuple or array), and a `VecOp` may return a vector of scalar samples or a
points-by-components matrix. The first batch selects the layout and the
real or complex value type. Explicit `value_type` overrides that type;
otherwise `options` determines the precision. Later batches must retain the
same shape and be convertible to the selected type.

Set `options.fixed_length` to interpolate at a prescribed number of nodes.
At zero length the series is empty and happy. A pointwise callback with
component or unknown output has zero columns until there are samples to
establish its width. A `VecOp` can supply its width in a zero-row matrix.
The default convergence rule looks for a negligible coefficient tail, with
an optional test at two additional points. Use `context` to supply initial
scale estimates and `execution` to control numerical work partitioning.

A custom refinement is called as `refinement(op, previous_values, options)`
with `nothing` for the first batch and returns `(values, give_up)`. A custom
convergence test is called as `convergence(coeffs, values, context, options)`
and returns `(happy, cutoff)` or `(happy, cutoff, epslevel)`.
"""
function approximate(F::Type{<:_ChebyshevSeries}, op::O; value_type=nothing,
                     options::ApproximationOptions=_chebtech_approximation_defaults(F, value_type),
                     context=nothing, execution::ExecutionOptions=ExecutionOptions()) where {O}
    R = _chebtech_point_precision(options, value_type)
    R <: _ChebReal || throw(ArgumentError("Chebyshev construction requires Float32 or Float64 precision"))
    o = _chebtech_approximation_precision(options, R)
    o.min_samples >= 1 && o.max_length >= 1 ||
        throw(ArgumentError("min_samples and max_length must be positive"))
    o.fixed_length === nothing || o.fixed_length >= 0 ||
        throw(ArgumentError("fixed_length must be nonnegative"))
    scales = context === nothing ? ConstructionContext(R) :
        ConstructionContext(R; hscale=context.hscale, vscale=context.vscale)
    return _chebtech_approximate(F, op, o, scales, value_type, _execution_threading(execution))
end

# Capture each array before a stateful callback can reuse its storage.
_chebtech_snapshot_sample(y) = y
_chebtech_snapshot_sample(y::AbstractArray) = copy(y)
_chebtech_raw_samples(op::O, x) where {O} = map(t -> _chebtech_snapshot_sample(op(t)), x)

function _chebtech_sample_type(::Type{R}, ::Nothing, ::Type{V}, values) where {R,V}
    V <: Real && return R
    V <: Complex && return Complex{R}
    return any(v -> v isa Complex, values) ? Complex{R} : R
end
_chebtech_sample_type(::Type, ::Type{T}, ::Type, values) where {T} = T

function _chebtech_scalar_samples(raw, R, value_type)
    T = _chebtech_sample_type(R, value_type, eltype(raw), raw)
    return raw isa Vector{T} ? raw : Vector{T}(raw)
end

function _chebtech_component_type(::Type{R}, ::Nothing, raw::AbstractVector{A}) where {R,A}
    V = eltype(A)
    V <: Real && return R
    V <: Complex && return Complex{R}
    if A <: Tuple && isconcretetype(A)
        types = fieldtypes(A)
        any(T -> T <: Complex, types) && return Complex{R}
        all(T -> T <: Real, types) && return R
    end
    return any(v -> any(z -> z isa Complex, v), raw) ? Complex{R} : R
end
_chebtech_component_type(::Type, ::Type{T}, raw) where {T} = T
_chebtech_is_components(y) = y isa Union{Tuple,AbstractArray}

function _chebtech_component_samples(raw, R, value_type)
    T = _chebtech_component_type(R, value_type, raw)
    isempty(raw) && return Matrix{T}(undef, 0, 0)
    m = length(first(raw))
    m > 0 || throw(DimensionMismatch("the callback must return at least one component"))
    values = Matrix{T}(undef, length(raw), m)
    for (i, y) in enumerate(raw)
        _chebtech_is_components(y) && length(y) == m ||
            throw(DimensionMismatch("the callback returned an inconsistent component width"))
        for (j, v) in enumerate(y)
            values[i, j] = v
        end
    end
    return values
end

_chebtech_pack_samples(raw::AbstractVector{<:Number}, R, T) = _chebtech_scalar_samples(raw, R, T)
_chebtech_pack_samples(raw::AbstractVector{<:Union{Tuple,AbstractArray}}, R, T) =
    _chebtech_component_samples(raw, R, T)
function _chebtech_pack_samples(raw, R, T)
    # A callback with runtime-dependent shape can still have a uniform batch.
    all(y -> y isa Number, raw) && return _chebtech_scalar_samples(raw, R, T)
    all(_chebtech_is_components, raw) && return _chebtech_component_samples(raw, R, T)
    throw(DimensionMismatch("the callback returned an inconsistent sample shape"))
end

_chebtech_native_sample(op::O, x, R, T) where {O} =
    _chebtech_pack_samples(_chebtech_raw_samples(op, x), R, T)
_chebtech_native_sample(op::VecOp, x, R, T) =
    _chebtech_batch_samples(op(x), length(x), R, T)

function _chebtech_batch_samples(value::Number, n, R, value_type)
    T = _chebtech_sample_type(R, value_type, typeof(value), (value,))
    return fill(T(value), n)
end
function _chebtech_batch_samples(raw::AbstractVector, n, R, value_type)
    length(raw) == n || throw(DimensionMismatch("expected $n scalar samples"))
    T = _chebtech_sample_type(R, value_type, eltype(raw), raw)
    return Vector{T}(raw)
end
function _chebtech_batch_samples(raw::AbstractMatrix, n, R, value_type)
    size(raw, 1) == n && size(raw, 2) > 0 ||
        throw(DimensionMismatch("expected a $n-row sample matrix with at least one component"))
    T = _chebtech_sample_type(R, value_type, eltype(raw), raw)
    return Matrix{T}(raw)
end
_chebtech_batch_samples(raw, n, R, value_type) =
    throw(DimensionMismatch("expected a number, sample vector, or sample matrix"))

_chebtech_same_samples(batch, values) =
    throw(DimensionMismatch("the callback changed the sample layout or component width"))
function _chebtech_same_samples(batch::C, values::C) where {C<:AbstractVecOrMat}
    size(batch, 2) == size(values, 2) ||
        throw(DimensionMismatch("the callback changed the component width"))
    # The result is already an owned array with the selected value type.
    return batch
end

# Keep an explicit value type visible to inference across the grid sampler call.
struct _ChebtechInitialSampler{O,T}
    op::O
    value_type::T
end
_ChebtechInitialSampler(op::O, ::Type{T}) where {O,T} =
    _ChebtechInitialSampler{O,Type{T}}(op, T)
(s::_ChebtechInitialSampler)(x::Vector{R}) where {R} =
    _chebtech_native_sample(s.op, x, R, s.value_type)

struct _ChebtechNativeSampler{O,C}
    op::O
    layout::C
end
function (s::_ChebtechNativeSampler{O,C})(x) where {O,C}
    T = eltype(C)
    batch = _chebtech_native_sample(s.op, x, real(T), T)
    return _chebtech_same_samples(batch, s.layout)::C
end

struct _ChebtechLegacySampler
    op::Any
end
(s::_ChebtechLegacySampler)(x) = evalop(s.op, x)

_chebtech_fit_nodes(T, n, ::Type{Float64}) = chebpts(T, n)
function _chebtech_fit_nodes(::Type{ChebTech1}, n, ::Type{Float32})
    n == 0 && return Float32[]
    return [sin(Float32(pi) * (Float32(k) / (2n))) for k in (1-n):2:(n-1)]
end
function _chebtech_fit_nodes(::Type{ChebTech2}, n, ::Type{Float32})
    n == 0 && return Float32[]
    n == 1 && return [0.0f0]
    m = n - 1
    return [sin(Float32(pi) * Float32(k) / (2m)) for k in -m:2:m]
end
# Exact double grids preserve the original grouping for sampling callbacks.

_chebtech_endpoint_values(v::Vector{T}) where {T} = [T(NaN); v; T(NaN)]
function _chebtech_endpoint_values(v::Matrix{T}) where {T}
    endpoint = fill(T(NaN), 1, size(v, 2))
    return [endpoint; v; endpoint]
end

function _chebtech_sample_grid(T, sample, x, skip_endpoints)
    if T === ChebTech2 && skip_endpoints && length(x) > 1
        return _chebtech_endpoint_values(sample(x[2:end-1]))
    end
    return sample(x)
end

function _chebtech_initial_fit(F, op::O, o::ApproximationOptions{R}, value_type) where {O,R}
    if o.fixed_length === 0
        x = R[]
        if op isa VecOp
            raw = op(x)
            if raw isa AbstractMatrix && size(raw) == (0, 0)
                T = _chebtech_sample_type(R, value_type, eltype(raw), raw)
                return Matrix{T}(undef, 0, 0), false
            end
            return _chebtech_batch_samples(raw, 0, R, value_type), false
        end
        raw = _chebtech_raw_samples(op, x)
        sample_type = eltype(raw)
        # Without samples, preserve the layout only if inference identifies it.
        if sample_type !== Union{} &&
           (sample_type <: Number || sample_type <: Union{Tuple,AbstractArray})
            return _chebtech_pack_samples(raw, R, value_type), false
        end
        T = value_type === nothing ? R : value_type
        return Matrix{T}(undef, 0, 0), false
    end
    T = _chebtech_series_tech(F)
    fixed = o.fixed_length !== nothing && !o.turbo
    if fixed || o.refinement isa _ApproximationMode
        n = fixed ? o.fixed_length : _chebtech_resampling_size(0, o.min_samples, o.max_length)[1]
        x = _chebtech_fit_nodes(T, n, R)
        if !fixed && o.extrapolate && T === ChebTech2 && n == 2
            _chebtech_extrapolation_error()
        end
        # Fixed-length construction samples the entire selected grid.
        sample = _ChebtechInitialSampler(op, value_type)
        values = _chebtech_sample_grid(T, sample, x, !fixed && o.extrapolate)
        return values, false
    end
    values, give_up = o.refinement(op, nothing, o)
    if give_up && values === nothing
        Tvalue = value_type === nothing ? R : value_type
        return Tvalue[], true
    end
    size(values, 1) <= o.max_length ||
        throw(DimensionMismatch("custom refinement exceeded max_length"))
    return _chebtech_batch_samples(values, size(values, 1), R, value_type), give_up
end

function _chebtech_approximate(F, op::O, o::ApproximationOptions, context, value_type, threading) where {O}
    values, give_up = _chebtech_initial_fit(F, op, o, value_type)
    return _chebtech_finish_fit(F, op, values, give_up, o, context, threading)
end

Base.@nospecializeinfer function _chebtech_finish_fit(F::Type{S}, @nospecialize(op), values::C,
                                                       give_up, o, context, threading) where {S,C<:AbstractVecOrMat}
    width = size(values, 2)
    if o.fixed_length === 0
        # Scalar output and zero-row batches with columns still have a known width.
        width > 0 && _chebtech_initial_scale(context.vscale, width)
        return _chebtech_owned(F, values, true, _chebtech_sample_scale(values), nothing)
    end
    initial_scale = _chebtech_initial_scale(context.vscale, width)
    tech = _chebtech_series_tech(F)
    if o.fixed_length !== nothing && !o.turbo
        safe_values = all(isnan, values) ? values : _chebtech_interpolation_values(tech, values)[1]
        coeffs = _chebtech_series_transform(F, safe_values, Val(true), threading)
        scale = _chebtech_sample_scale(safe_values)
        return _chebtech_owned(F, coeffs, true, scale, nothing)
    elseif give_up || isempty(values)
        coeffs = similar(values, 0, Base.tail(size(values))...)
        return _chebtech_owned(F, coeffs, false, _chebtech_sample_scale(coeffs), nothing)
    end
    # Specialize the adaptive loop on the layout. The sampling kernel
    # receives the concrete callback through dispatch.
    sampling = _ChebtechNativeSampler{Any,C}(op, similar(values, 0, Base.tail(size(values))...))
    coeffs, happy, scale, tol, _ = _chebtech_adaptive_fit(F, sampling, values, o, context.hscale, initial_scale, threading)
    if happy && o.turbo
        coeffs = _chebtech_turbo_fit(op, coeffs, o.fixed_length, threading)
        return _chebtech_series_from_data(F, coeffs::C, nothing, true, nothing, nothing, threading)
    end
    # A supplied scale can give an infinite relative tolerance for exactly
    # zero data. The convergence rule handles that limit internally.
    if tol !== nothing && !all(x -> isfinite(x) && x >= 0, tol)
        tol = nothing
    end
    return _chebtech_owned(F, coeffs::C, happy, _chebtech_fit_metadata(values, scale),
                           _chebtech_fit_metadata(values, tol))
end

_chebtech_fit_metadata(v::AbstractVector, scale::Vector) = only(scale)
_chebtech_fit_metadata(v::AbstractMatrix, scale::Vector) = scale
_chebtech_fit_metadata(v, ::Nothing) = nothing

_chebtech_initial_scale(scale::Real, width) = fill(scale, width)
function _chebtech_initial_scale(scale::Vector, width)
    length(scale) == width || throw(DimensionMismatch("vscale must have one entry per component"))
    return copy(scale)
end

function _chebtech_refine_grid(T, sample, previous, o::ApproximationOptions{R}) where {R}
    n = size(previous, 1)
    if o.refinement === _ResamplingRefinement
        m, give_up = _chebtech_resampling_size(n, o.min_samples, o.max_length)
        give_up && return previous, true
        x = _chebtech_fit_nodes(T, m, R)
        return _chebtech_sample_grid(T, sample, x, o.extrapolate), false
    elseif T === ChebTech1
        n >= o.max_length && return previous, true
        m = min(3n, o.max_length)
        x = _chebtech_fit_nodes(T, m, R)
        m < 3n && return sample(x), false
        left = sample(x[1:3:end-2])
        right = sample(x[3:3:end])
        values = _chebtech_refined_storage(sample, previous, m, left, right)
        values[1:3:m, :] = _tomat(left)
        values[2:3:m, :] = _tomat(previous)
        values[3:3:m, :] = _tomat(right)
    else
        if n == 1
            # The one-point second-kind grid at zero is nested in three
            # points. With a two-point cap, take the endpoints instead.
            m = min(3, o.max_length)
            (m == 1 || (m == 2 && o.extrapolate)) && return previous, true
            x = _chebtech_fit_nodes(T, m, R)
            return _chebtech_sample_grid(T, sample, x, o.extrapolate), false
        end
        m = 2n - 1
        m > o.max_length && return previous, true
        x = _chebtech_fit_nodes(T, m, R)
        new_samples = sample(x[2:2:end-1])
        values = _chebtech_refined_storage(sample, previous, m, new_samples)
        values[1:2:m, :] = _tomat(previous)
        values[2:2:m, :] = _tomat(new_samples)
    end
    return values, false
end

_chebtech_refined_storage(::_ChebtechNativeSampler, previous, rows, batches...) =
    similar(previous, rows, Base.tail(size(previous))...)
_chebtech_refined_storage(::_ChebtechLegacySampler, previous, rows, batches...) =
    Matrix{promote_type(eltype(previous), map(eltype, batches)...)}(undef, rows, size(first(batches), 2))

# A custom native refinement can maintain its own sampling state. The output
# still passes through the same precision and shape checks before the fit.
function _chebtech_refine_custom(sample::_ChebtechNativeSampler{O,C}, previous, o) where {O,C}
    values, give_up = o.refinement(sample.op, previous, o)
    give_up && return previous, true
    n = size(values, 1)
    0 < n <= o.max_length || throw(DimensionMismatch("custom refinement returned an invalid sample count"))
    T = eltype(C)
    packed = _chebtech_batch_samples(values, n, real(T), T)
    return _chebtech_same_samples(packed, previous)::C, false
end

function _chebtech_interpolation_values(T, values)
    all(isfinite, values) && return values, nothing, nothing
    return _chebtech_fit_extrapolate(T, values)
end

function _chebtech_fit_extrapolate(T, values::C) where {C<:AbstractVecOrMat}
    R = real(eltype(values))
    n = size(values, 1)
    mask_nan = vec(any(isnan, _tomat(values); dims=2))
    mask_inf = vec(any(isinf, _tomat(values); dims=2))
    mask = mask_nan .| mask_inf
    x = _chebtech_fit_nodes(T, n, R)
    w = _chebtech_fit_weights(T, n, R)
    safe = _chebtech_extrapolate(_tomat(values), x, w, mask)
    return (values isa Vector ? vec(safe) : safe)::C, mask_nan, mask_inf
end

_chebtech_fit_weights(T, n, ::Type{Float64}) = barywts(T, n)
_chebtech_fit_weights(::Type{ChebTech2}, n, ::Type{Float32}) = Float32.(barywts(ChebTech2, n))
function _chebtech_fit_weights(::Type{ChebTech1}, n, ::Type{Float32})
    n == 1 && return [1.0f0]
    w = [sin((Float32(n-k) + 0.5f0) * Float32(pi) / n) for k in 1:n]
    for k in 1:n÷2
        w[k] = w[n-k+1]
    end
    for k in n-1:-2:1
        w[k] = -w[k]
    end
    return w
end

_chebtech_fit_transform(F, sample::_ChebtechNativeSampler, values, dir, threading) =
    _chebtech_series_transform(F, values, dir, threading)
_chebtech_fit_transform(F, sample::_ChebtechLegacySampler, values, dir, threading) =
    _chebtech_legacy_fit_transform(_chebtech_series_tech(F), values, dir, threading)

function _chebtech_legacy_fit_transform(T, values, dir, threading)
    if size(values, 1) <= 1
        return values
    end
    if T === ChebTech2
        # Keep one batched transform, with FFTW selecting threads by size.
        return narrowreal(_chebtech_transform(T, _chebtech2_fft_input(values), dir, threading;
                                              r2r_chunking=false))
    end
    return narrowreal(_chebtech_data_transform(T, values, dir, threading))
end

function _chebtech_fit_scales!(scales, values, finite_only)
    for (j, col) in enumerate(eachcol(values))
        s = scales[j]
        @inbounds for v in col
            valid = finite_only ? isfinite(v) : !isnan(v)
            valid && (s = mmax(s, abs(v)))
        end
        scales[j] = s
    end
    return scales
end

_chebtech_fit_rtol(tol::Real, columns) = fill(tol, columns)
function _chebtech_fit_rtol(tol::Vector, columns)
    isempty(tol) && throw(ArgumentError("rtol must have at least one entry"))
    return length(tol) == columns ? copy(tol) : fill(mmaximum(tol), columns)
end

function _chebtech_adaptive_fit(F, sample::S, values::C, o::ApproximationOptions{R},
                                hscale::R, running_scale::Vector{R}, threading,
                                legacy_state=nothing) where {S,C,R}
    T = _chebtech_series_tech(F)
    rtol = _chebtech_fit_rtol(o.rtol, size(values, 2))
    envelope = R[]
    sample_scale = similar(rtol)
    check_scale = similar(rtol)
    while true
        # Record only finite sampled values before interpolating NaNs or Infs.
        _chebtech_fit_scales!(running_scale, values, true)
        safe, mask_nan, mask_inf = _chebtech_interpolation_values(T, values)
        coeffs = _chebtech_fit_transform(F, sample, safe, Val(true), threading)
        _chebtech_fit_scales!(fill!(sample_scale, R(NaN)), safe, false)
        copyto!(check_scale, running_scale)
        if sample isa _ChebtechLegacySampler
            # MATLAB's happinessCheck also includes the scale of the current
            # coefficient expansion, obtained by transforming back to values.
            value_check = _chebtech_fit_transform(F, sample, coeffs, Val(false), threading)
            _chebtech_fit_scales!(check_scale, value_check, false)
        else
            check_scale .= mmax.(check_scale, sample_scale)
        end
        happy, cutoff, tol = _chebtech_convergence_check(F, sample, coeffs, safe,
            hscale, check_scale, sample_scale, rtol, o, envelope)
        if happy && o.sample_test
            # MATLAB normalizes the tolerance width for chopping only.
            sample_tol = sample isa _ChebtechLegacySampler ? o.rtol : rtol
            happy = _chebtech_sample_test(sample, coeffs, hscale, check_scale, sample_scale, sample_tol)
        end
        if happy
            coeffs = _chebtech_fit_truncate(coeffs, cutoff)
            return coeffs, true, sample_scale, tol, values
        end
        if mask_nan !== nothing
            # After failure restore exceptional *rows*, including the NaN/Inf
            # priority for mixed-column callbacks.
            safe = copy(safe)
            _tomat(safe)[mask_nan, :] .= eltype(safe)(NaN)
            _tomat(safe)[mask_inf, :] .= eltype(safe)(Inf)
            values = safe
        end
        refined, give_up = o.refinement isa _ApproximationMode ?
            _chebtech_refine_grid(T, sample, values, o) : _chebtech_refine_custom(sample, values, o)
        if give_up
            return coeffs, false, sample_scale, tol, values
        end
        if legacy_state !== nothing && size(refined, 2) != length(running_scale)
            # A fresh legacy grid can change width. Resume with the new batch
            # and let the compatibility loop broadcast its scale row.
            return _chebtech_resume_legacy_fit(T, sample, refined, running_scale, legacy_state...)
        end
        values = refined
    end
end

@noinline function _chebtech_resume_legacy_fit(T, sample, values, running_scale, data, pref)
    data = copy(data)
    data.vscale = rowmat(running_scale)
    f, last_values = _chebtech_legacy_populate(T(), sample.op, data, pref, values)
    return f.coeffs, f.ishappy, nothing, nothing, last_values
end

function _chebtech_fit_truncate(c, n)
    size(c, 1) == n && return c
    cols = Base.tail(size(c))
    if n < size(c, 1)
        return c[1:max(n, 0), map(_ -> Colon(), cols)...]
    end
    out = zeros(eltype(c), n, cols...)
    for (column, src) in zip(eachcol(out), eachcol(c))
        copyto!(column, 1, src, 1, length(src))
    end
    return out
end

function _chebtech_sample_test(sample, coeffs, hscale::R, scale, sample_scale, rtol) where {R}
    x = R[-0.357998918959666, 0.036785641195074]
    op_vals = _tomat(sample(x))
    # MATLAB broadcasts a singleton callback row across both test points.
    nrows = size(op_vals, 1)
    nrows in (1, length(x)) ||
        throw(DimensionMismatch("expected one or two rows from the sample-test callback"))
    c = _tomat(coeffs)
    columns = only(Base.Broadcast.broadcast_shape((axes(c, 2),), (axes(op_vals, 2),), axes(rtol)))
    T = eltype(c)
    for j in columns
        k = min(j, size(c, 2))
        col = view(c, :, k)
        vj = min(j, size(op_vals, 2))
        tol = rtol isa Real ? rtol : rtol[min(j, end)]
        tolerance = sqrt(mmax(eps(R), tol)) * mmax(hscale * sample_scale[k], scale[k])
        err = mmax(abs(op_vals[1, vj] - _chebtech_clenshaw_at(x[1], col, T, R)),
                   abs(op_vals[nrows, vj] - _chebtech_clenshaw_at(x[2], col, T, R)))
        err <= tolerance || return false
    end
    return !isempty(columns)
end

function _chebtech_convergence_check(F, sample, coeffs, values, hscale::R, scale,
                                    sample_scale, rtol, o, envelope) where {R}
    if o.convergence === _StandardConvergence
        return _chebtech_standard_fit(coeffs, hscale, scale, sample_scale, rtol, envelope)
    elseif o.convergence === _ClassicConvergence
        x = _chebtech_fit_nodes(_chebtech_series_tech(F), size(values, 1), R)
        return _chebtech_classic_fit(_tomat(coeffs), _tomat(values), x, hscale, scale, rtol)
    elseif o.convergence === _StrictConvergence
        happy, cutoff = _chebtech_strict_fit(_tomat(coeffs), scale, rtol,
                                            sample isa _ChebtechLegacySampler)
        return happy, cutoff, rtol
    elseif o.convergence === _LooseConvergence
        cheb_error("CHEBFUN:CHEBTECH:looseCheck:notDone", "This file is not implemented yet.")
    elseif o.convergence === _PlateauConvergence
        return _chebtech_plateau_fit(_tomat(coeffs), scale, sample_scale, rtol)
    end
    context = ConstructionContext(R; hscale, vscale=_chebtech_fit_metadata(values, scale))
    result = o.convergence(coeffs, values, context, o)
    happy, cutoff = result
    tol = length(result) == 2 ? nothing : _chebtech_initial_scale(
        _chebtech_option_tol(R, result[3]), size(coeffs, 2))
    return happy, Int(cutoff), tol
end

function _chebtech_standard_fit(coeffs, hscale::R, scale, sample_scale, rtol,
                               envelope::Vector{R}) where {R}
    all(col -> any(isnan, col), eachcol(coeffs)) &&
        cheb_error("CHEBFUN:CHEBTECH:standardCheck:nanEval", "Function returned NaN when evaluated.")
    n = size(coeffs, 1)
    resize!(envelope, n)
    tol = rtol .* mmax.(hscale, scale ./ sample_scale)
    cutoff = 0
    for (j, col) in enumerate(eachcol(coeffs))
        col_cutoff = _chebtech_chop_index(col, tol[j], envelope, R)
        col_cutoff < n || return false, n, tol
        cutoff = max(cutoff, col_cutoff)
    end
    return true, cutoff, tol
end

_chebtech_tail_length(n) = min(n, max(5, Int(mround((n - 1) / 8))))

# The Chebfun v4 check relaxes the tolerance with the length of the tail
# and the condition estimate from finite differences.
function _chebtech_classic_fit(c, v, x, hscale::R, scale, rtol) where {R}
    n, m = size(c)
    n < 2 && return false, n, rtol
    any(isnan, c) &&
        cheb_error("CHEBFUN:CHEBTECH:classicCheck:nanEval", "Function returned NaN when evaluated.")
    iszero(maximum(scale)) && return true, 1, rtol
    any(isinf, scale) && return false, n, rtol

    test_length = _chebtech_tail_length(n)
    min_prec = R(1e-4)
    tail_err = min(eps(R) * test_length, min_prec)
    vscale = map(s -> iszero(s) ? one(R) : s, scale)
    tol = similar(rtol)
    for j in 1:m
        gradient = zero(R)
        @inbounds for i in 2:n
            gradient = mmax(gradient, abs((v[i, j] - v[i-1, j]) / (x[i] - x[i-1])))
        end
        cond = mmin(eps(hscale) / vscale[j] * gradient, min_prec)
        tol[j] = mmax(mmax(rtol[j], cond), tail_err)
    end

    ac = abs.(c) ./ transpose(vscale)
    all(j -> mmaximum(view(ac, n-test_length+1:n, j)) < tol[j], 1:m) ||
        return false, 0, tol
    last_large = findlast(i -> any(j -> ac[i, j] >= tol[j], 1:m), 1:n)
    last_large === nothing && return true, 1, tol
    tloc = last_large + 1
    tail = ac[n:-1:tloc, :]
    for j in 1:m
        largest = eps(R) / 4
        for i in axes(tail, 1)
            largest = max(largest, tail[i, j])
            tail[i, j] = largest
        end
    end
    # Compare the gain in accuracy against the retained length.
    gain = mlog(R(1e3) .* (transpose(tol) ./ tail)) ./ ((n-1):-1:(tloc-1))
    scores = view(gain, 3:size(gain, 1), :)
    chop = size(scores, 1) == 1 ? mfindmax(vec(scores))[2] :
        minimum(mfindmax(col)[2] for col in eachcol(scores))
    return true, n - chop - 2, tol
end

function _chebtech_strict_fit(c, scale, tol, legacy)
    n, m = size(c)
    n < 2 && return false, n
    iszero(maximum(scale)) && return true, 1
    any(isinf, scale) && return false, n
    any(isnan, c) &&
        cheb_error("CHEBFUN:CHEBTECH:strictCheck:nanEval", "Function returned NaN when evaluated.")
    testing = copy(c)
    for j in 1:m, i in 1:n
        if abs(c[i, j]) / scale[j] <= tol[j]
            testing[i, j] = zero(eltype(c))
        end
    end
    test_length = _chebtech_tail_length(n)
    any(!iszero, view(testing, n-test_length+1:n, :)) && return false, n
    if legacy
        # Keep the signed cutoff of MATLAB's strictCheck implementation.
        cutoff = findlast(i -> real(mfindmax(view(testing, i, :))[1]) > 0, 1:n)
        return true, something(cutoff, n)
    end
    # The documented strict cutoff retains any coefficient whose magnitude
    # exceeds the tolerance, including negative and imaginary coefficients.
    cutoff = findlast(i -> any(!iszero, view(testing, i, :)), 1:n)
    return true, something(cutoff, 1)
end

function _chebtech_plateau_fit(c, scale, sample_scale, rtol::Vector{R}) where {R}
    n, m = size(c)
    all(col -> any(isnan, col), eachcol(c)) &&
        cheb_error("CHEBFUN:CHEBTECH:plateauCheck:nanEval", "Function returned NaN when evaluated.")
    requested_tol = mmaximum(rtol)
    tol = fill(requested_tol, m)
    iszero(mmaximum(sample_scale)) && return true, 1, tol
    any(isinf, sample_scale) && return false, n, tol
    n90 = ceil(Int, 0.90 * n)
    cutoff = 0
    for j in 1:m
        abs_coeffs = abs.(view(c, 1:n90, j))
        vs = mmax(mmaximum(abs_coeffs), scale[j])
        abs_coeffs .*= inv(vs)
        happy, tol[j], col_cutoff = _plateauCheckColumn(abs_coeffs, requested_tol)
        cutoff = max(cutoff, col_cutoff)
        happy || return false, cutoff, tol
    end
    return true, cutoff, tol
end

Base.@nospecializeinfer function _chebtech_turbo_fit(@nospecialize(op), c::C, fixed, threading) where {C<:AbstractVecOrMat}
    T = eltype(c)
    R = real(T)
    n = fixed === nothing ? 2size(c, 1) : fixed
    n == 0 && return similar(c, 0, Base.tail(size(c))...)
    rho = mexp(abs(mlog(eps(R))) / size(c, 1)) ^ (R(2) / 3)
    K = 4n
    z = [rho * cis(R(2pi) * k / K) for k in 0:K-1]
    x = [(zi + inv(zi)) / 2 for zi in z]
    values = _chebtech_native_sample(op, x, R, Complex{R})
    ndims(values) == ndims(c) && size(values, 2) == size(c, 2) ||
        throw(DimensionMismatch("the callback changed the sample layout on the contour"))
    fourier = _chebtech_fftcols(_tomat(values); threading)
    out = similar(c, n, Base.tail(size(c))...)
    for j in axes(c, 2), k in 1:n
        v = (fourier[k, j] / K) / (rho ^ (k-1))
        out[k, j] = (k == 1 ? 1 : 2) * (T <: Real ? real(v) : v)
    end
    return out
end

# Only the built-in, ordinary constructor contract crosses this adapter.
# Legacy callback preferences and turbo keep their original mutable state.
Base.@nospecializeinfer function _chebtech_try_adaptive(T::Type{<:ChebTech}, @nospecialize(op), data, pref)
    ref, check = pref.refinementFunction, pref.happinessCheck
    ref isa Union{AbstractString,Symbol} && check isa Union{AbstractString,Symbol} || return nothing
    refinement, convergence = lowercase(String(ref)), lowercase(String(check))
    refinement in ("nested", "resampling") || return nothing
    convergence in ("standard", "classic", "strict", "loose", "plateau") || return nothing
    pref.useTurbo === false && pref.sampleTest isa Bool && pref.extrapolate isa Bool || return nothing
    min_samples, max_length, fixed = pref.minSamples, pref.maxLength, pref.fixedLength
    min_samples isa Real && max_length isa Real && fixed isa Real || return nothing
    isinteger(min_samples) && isinteger(max_length) && 2 <= min_samples && 2 <= max_length ||
        return nothing
    isnan(fixed) || (isinteger(fixed) && fixed >= 0) || return nothing
    pref.extrapolate && T === ChebTech2 && max_length < 3 && return nothing

    hscale, vscale = data.hscale, data.vscale
    hscale isa Float64 || hscale isa Int || return nothing
    scale = if vscale isa Real
        Float64(vscale)
    elseif vscale isa AbstractMatrix{<:Real} && size(vscale, 1) == 1
        length(vscale) == 1 ? Float64(only(vscale)) : Vector{Float64}(vec(vscale))
    else
        return nothing
    end
    tol = pref.chebfuneps
    if tol isa AbstractMatrix{<:Real}
        size(tol, 1) == 1 || return nothing
        tol = vec(tol)
    end
    tol isa Real || tol isa AbstractVector{<:Real} || return nothing
    o = ApproximationOptions(Float64; rtol=tol, min_samples, max_length,
        fixed_length=isnan(fixed) ? nothing : Int(fixed), extrapolate=pref.extrapolate,
        sample_test=pref.sampleTest, refinement, convergence)
    F = _chebtech_native_family(T)
    sample = _ChebtechLegacySampler(op)
    return _chebtech_legacy_fit(F, sample, o, Float64(hscale), scale, data, pref)
end

function _chebtech_legacy_fit(F, sample::_ChebtechLegacySampler, o, hscale, scale, data, pref)
    T = _chebtech_series_tech(F)
    threading = _execution_threading()
    fixed = o.fixed_length
    if fixed !== nothing
        # MATLAB samples the full grid, then imports the callback output as
        # numeric data. VecOp can supply a different number of samples.
        values = sample(_chebtech_fit_nodes(T, fixed, Float64))
        safe = all(isnan, values) ? values : _chebtech_interpolation_values(T, values)[1]
        c = _chebtech_fit_transform(F, sample, safe, Val(true), threading)
        f = T()
        setfield!(f, :coeffs, narrowreal(_chebtech_fit_truncate(c, fixed)))
        setfield!(f, :ishappy, true)
        return f
    end
    n = _chebtech_resampling_size(0, o.min_samples, o.max_length)[1]
    x = _chebtech_fit_nodes(T, n, Float64)
    values = _chebtech_sample_grid(T, sample, x, o.extrapolate)
    # Legacy VecOp may return a different number of rows. Keep its exact
    # error and cutoff behavior if the initial layout is irregular.
    width = size(values, 2)
    dimensioned_check = o.convergence === _ClassicConvergence || o.convergence === _StrictConvergence
    if size(values, 1) != n || (scale isa Vector && length(scale) != width) ||
       (dimensioned_check && o.rtol isa Vector && !(length(o.rtol) in (1, width)))
        f, last_values = _chebtech_legacy_populate(T(), sample.op, copy(data), pref, values)
        return f.ishappy ? f : _chebtech_unhappy(f, last_values, pref)
    end
    initial_scale = _chebtech_initial_scale(scale, width)
    coeffs, happy, _, _, last_values = _chebtech_adaptive_fit(F, sample, values, o,
        hscale, initial_scale, threading, (data, pref))
    f = T()
    setfield!(f, :coeffs, narrowreal(coeffs))
    setfield!(f, :ishappy, happy)
    return happy ? f : _chebtech_unhappy(f, last_values, pref)
end
