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
function approximate(F::Type{S}, op::O; value_type=nothing,
                     options::ApproximationOptions=_chebtech_approximation_defaults(F, value_type),
                     context=nothing, execution::ExecutionOptions=ExecutionOptions()) where {S<:_ChebyshevSeries,O}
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

# Trigonometric construction retains these sampling adapters until its migration.
struct _ChebtechNativeSampler{O,C}
    op::O
    layout::C
end
function (s::_ChebtechNativeSampler{O,C})(x) where {O,C}
    T = eltype(C)
    batch = _chebtech_native_sample(s.op, x, real(T), T)
    return _chebtech_same_samples(batch, s.layout)::C
end

struct _ChebtechLegacySampler{V}
    op::Any
    value_type::V
    detect_complex::Bool
    strict_shape::Bool
end
_ChebtechLegacySampler(op, ::Type{T}, detect_complex::Bool, strict_shape::Bool) where {T} =
    _ChebtechLegacySampler{Type{T}}(op, T, detect_complex, strict_shape)
_ChebtechLegacySampler(op) = _ChebtechLegacySampler(op, nothing, false, false)
_ChebtechLegacySampler(op, data) = _ChebtechLegacySampler(op,
    _chebtech_construction_type(data),
    isfield(data, :_chebfun_detect_complex) && data._chebfun_detect_complex === true,
    isfield(data, :_chebfun_strict_shape) && data._chebfun_strict_shape === true)
(s::_ChebtechLegacySampler)(x) =
    _chebtech_requested_values(_chebtech_legacy_samples(s.op, x, s.detect_complex, s.value_type), s.value_type)

const _ChebtechInitialStorage = Base.RefValue{Union{Nothing,Type{Float64},Type{ComplexF64}}}

function _chebtech_construction_type(data)
    isfield(data, :_chebfun_value_type) || return nothing
    selection = data._chebfun_value_type
    return selection isa _ChebtechInitialStorage ? selection[] : selection
end

function _chebtech_fixed_storage(data)
    # An inferred 1D fit marks its storage selection as provisional.
    if isfield(data, :_chebfun_strict_shape) && data._chebfun_strict_shape === false
        return nothing
    end
    return _chebtech_construction_type(data)
end

_chebtech_initial_storage!(data, values, value_type) = value_type
function _chebtech_initial_storage!(data, values, ::Nothing)
    isfield(data, :_chebfun_value_type) || return nothing
    selection = data._chebfun_value_type
    selection isa _ChebtechInitialStorage || return nothing
    # Classify the batch already sampled. Only a later widening replays it.
    return selection[] = eltype(values)
end

_chebtech_refine_custom(sample::_ChebtechNativeSampler, previous, o) =
    _chebtech_custom_batch(o.refinement, sample.op, previous, o, false)

# Opaque closures capture the current method world. Each packet has the same
# input and output types for every callable with this sample representation.
const TypedCallback{Y,A} = Core.OpaqueClosure{A,Y}

@static if VERSION < v"1.12"
    # Julia 1.11 accepts an opaque closure argument signature only. Give
    # its inferred return type through a concrete callable with an erased
    # payload, including when the user's callback always throws.
    struct _ChebtechCallbackThunk{Y}
        f::Any
    end

    Base.@nospecializeinfer @noinline function (thunk::_ChebtechCallbackThunk{Y})(args...) where {Y}
        # This fallback preserves the declared ABI when inference finds an
        # always-throwing callback. Its erased call stays at the callback boundary.
        return thunk.f(args...)::Y
    end
end

Base.@nospecializeinfer @noinline function _chebtech_typed_callback(
    @nospecialize(f), ::Type{Y}, ::Type{A}) where {Y,A}
    @static if VERSION < v"1.12"
        thunk = _ChebtechCallbackThunk{Y}(f)
        return Base.Experimental.@opaque A ((args...) -> thunk(args...))
    else
        return Base.Experimental.@opaque (A -> Y) ((args...) -> f(args...))
    end
end

@enum _ChebtechSampleMode::UInt8 _ChebtechNestedBatch _ChebtechFullGrid _ChebtechCheckBatch

struct _ChebtechWiden <: Exception
    value::ComplexF64
end

# A full-grid width change invalidates the interleaved sample buffers.
struct _ChebtechResize <: Exception
    grid_rows::Int
    sample_shape::Tuple{Int,Int}
end

struct _ChebtechFitCallbacks{C,R,F,H}
    sample::Union{Nothing,TypedCallback{C,Tuple{Vector{R},Int,_ChebtechSampleMode}}}
    refine::F
    converge::H
    legacy::Bool

    function _ChebtechFitCallbacks{C,R}(sample, refine::F, converge::H, legacy) where {C,R,F,H}
        return new{C,R,F,H}(sample, refine, converge, legacy)
    end
end

function _chebtech_sample(callbacks::_ChebtechFitCallbacks{C,R}, x::Vector{R}, width::Int,
                          mode::_ChebtechSampleMode) where {C,R}
    # JET flags this call as dynamic. The opaque closure lowers to its saved
    # thunk pointer and the input and output types are fixed by the packet.
    return something(callbacks.sample)(x, width, mode)
end

struct _ChebtechNativeBatch{O,C}
    op::O
end
(s::_ChebtechNativeBatch{O,C})(x, width, mode) where {O,C} =
    _chebtech_native_batch(s.op, x, C, width)

struct _ChebtechLegacyBatch{O,C,S}
    op::O
    detect_complex::Bool
    resize::Bool
end

Base.@nospecializeinfer function _chebtech_sample_callback(
    @nospecialize(op), ::Type{C}, ::Type{R}, ::Val{false}) where {C,R}
    sample = _ChebtechNativeBatch{typeof(op),C}(op)
    return _chebtech_batch_callback(sample, C, Tuple{Vector{R},Int,_ChebtechSampleMode})
end

Base.@nospecializeinfer @noinline function _chebtech_sample_callback(
    @nospecialize(op), ::Type{C}, ::Type{R}, ::Val{true},
    detect_complex::Bool=false, resize::Bool=true) where {C,R}
    scalar = _chebtech_scalar_layout(op, R)
    sample = _ChebtechLegacyBatch{typeof(op),C,scalar}(op, detect_complex, resize)
    return _chebtech_batch_callback(sample, C, Tuple{Vector{R},Int,_ChebtechSampleMode})
end

Base.@nospecializeinfer function _chebtech_scalar_layout(@nospecialize(op), ::Type{R}) where {R}
    op isa VecOp && return false
    V = Base.promote_op(_chebtech_legacy_point, typeof(op), R)
    return V !== Union{} && V <: Union{Float64,ComplexF64}
end

# The factory is shared. The opaque closure compiles with the actual type
# of its runtime capture, keeping calls in the saved thunk concrete.
@static if VERSION < v"1.12"
    Base.@nospecializeinfer @noinline function _chebtech_batch_callback(
        @nospecialize(sample), ::Type{C}, ::Type{A}) where {C,A}
        # A return type assertion inside this closure trips Julia 1.11's
        # opaque closure inference. The concrete callable returns C.
        packet = Base.Experimental.@opaque A ((args...) -> sample(args...))
        packet isa TypedCallback{C,A} && return packet::TypedCallback{C,A}
        # Preserve the declared signature even if a callback always throws.
        return _chebtech_typed_callback(sample, C, A)::TypedCallback{C,A}
    end
else
    const _chebtech_batch_callback = _chebtech_typed_callback
end

function (s::_ChebtechLegacyBatch{O,C,S})(x, width, mode) where {O,C,S}
    batch = S ? _chebtech_legacy_scalar_batch(s.op, x, eltype(C), s.detect_complex) :
        _chebtech_callback_samples(s.op, x, eltype(C), s.detect_complex)
    resize = s.resize
    if (!resize || mode != _ChebtechCheckBatch) && size(batch, 2) != width
        resize && mode == _ChebtechFullGrid && throw(_ChebtechResize(length(x), size(batch)))
        throw(DimensionMismatch("the callback changed the component width"))
    end
    if !resize && size(batch, 1) != length(x)
        throw(DimensionMismatch("the callback changed the sample count"))
    end
    return batch::C
end

function _chebtech_callback_samples(op::O, x::Vector{Float64}, ::Type{T}, detect_complex) where {O,T}
    isempty(x) && return Matrix{T}(undef, 0, 0)
    # Pack each result directly. A complex-coordinate retry can change the
    # return type, which would otherwise require a widening collector.
    firstval = _chebtech_legacy_point(op, x[1])
    width = length(firstval)
    values = Matrix{T}(undef, length(x), width)
    _chebtech_store_sample!(values, 1, firstval, detect_complex)
    for i in 2:length(x)
        value = _chebtech_legacy_point(op, x[i])
        length(value) == width || cheb_error("CHEBFUN:evalop:arraySize",
            "Array-valued function returned values of inconsistent size.")
        _chebtech_store_sample!(values, i, value, detect_complex)
    end
    return _chebtech_normalize_sample_reality!(values)
end

function _chebtech_callback_samples(op::VecOp, x::Vector{Float64}, ::Type{T}, detect_complex) where {T}
    values = detect_complex ? _chebtech_classify_batch(op, x) : _tomatrix_n(op.f(x), length(x))
    return _chebtech_requested_values(values, T)
end

function _chebtech_store_sample!(values::Matrix{T}, i, sample, detect_complex) where {T}
    for j in axes(values, 2)
        value = _chebtech_convert_sample(sample[j], T, detect_complex)
        @inbounds values[i, j] = value
    end
    return nothing
end

@inline function _chebtech_convert_sample(v, ::Type{T}, detect_complex) where {T}
    if T === Float64 && v isa Complex
        (detect_complex || !iszero(imag(v))) && throw(_ChebtechWiden(v))
        return real(v)
    end
    return v
end

function _chebtech_normalize_sample_reality!(values::Matrix{T}, detect_complex=false) where {T}
    if T === ComplexF64 && !detect_complex && all(isreal, values)
        @inbounds for i in eachindex(values)
            values[i] = complex(real(values[i]))
        end
    end
    return values
end

# Match the DomainError retry in evalop while keeping the scalar callback
# concrete for both coordinate types.
@inline function _chebtech_legacy_point(op, x)
    try
        return op(x)
    catch err
        err isa DomainError || rethrow()
        y = try
            op(complex(x))
        catch
            NaN
        end
        return _evalpt_narrow(y)
    end
end

function _chebtech_legacy_scalar_batch(op::O, x, ::Type{T}, detect_complex) where {O,T}
    isempty(x) && return Matrix{T}(undef, 0, 0)
    values = Matrix{T}(undef, length(x), 1)
    @inbounds for i in eachindex(x)
        values[i] = _chebtech_convert_sample(_chebtech_legacy_point(op, x[i]), T, detect_complex)
    end
    # Legacy evalop narrows an all-real complex batch before storing it.
    return _chebtech_normalize_sample_reality!(values, detect_complex)
end

function _chebtech_native_batch(op::O, x, ::Type{C}, width) where {O,C}
    T = eltype(C)
    batch = _chebtech_native_sample(op, x, real(T), T)
    batch isa C && size(batch, 2) == width ||
        throw(DimensionMismatch("the callback changed the sample layout or component width"))
    return batch
end

# Known return types can use the established MATLAB conversion directly.
# With an unknown return type, classify the actual samples before narrowing
# an all-real complex batch.
Base.@nospecializeinfer @noinline function _chebtech_legacy_samples(
    @nospecialize(op), x, detect_complex, ::Type{T}) where {T}
    if x isa Vector{Float64} && _chebtech_scalar_layout(op, Float64)
        # The first batch specializes on the user's callback at this boundary.
        return _chebtech_legacy_scalar_batch(op, x, T, detect_complex)::Matrix{T}
    end
    return _chebtech_legacy_samples(op, x, detect_complex, nothing)
end

Base.@nospecializeinfer @noinline function _chebtech_legacy_samples(
    @nospecialize(op), x, detect_complex, ::Nothing=nothing)
    # Polymorphic legacy callbacks can return data whose layout is known
    # only after evaluation. Normalize it at that boundary, so JET's
    # dynamic call diagnostics here cannot flow into batch shape checks.
    detect_complex || return evalop(op, x)::NumMat
    return _chebtech_classify_batch(op, x)::NumMat
end

function _chebtech_classify_batch(op::O, x) where {O}
    raw = _chebtech_raw_samples(t -> _evalpt(op, t), x)
    values = _stackvals(raw, length(x))
    return any(_chebtech_has_complex, raw) ? Matrix{ComplexF64}(values) : values
end

function _chebtech_classify_batch(op::VecOp, x)
    raw = op(x)
    values = _tomatrix_n(raw, length(x))
    return _chebtech_has_complex(raw) ? Matrix{ComplexF64}(values) : values
end

_chebtech_has_complex(::Complex) = true
_chebtech_has_complex(::Any) = false
_chebtech_has_complex(x::AbstractArray) = eltype(x) <: Complex || any(_chebtech_has_complex, x)
_chebtech_has_complex(x::Tuple) = any(_chebtech_has_complex, x)

@noinline function _chebtech_refine_callback(refine::F, op::O, o, ::Type{C}, legacy) where {F,O,C}
    step = previous -> _chebtech_custom_batch(refine, op, previous, o, legacy)
    return _chebtech_batch_callback(step, Tuple{C,Bool}, Tuple{C})
end

function _chebtech_custom_batch(refine, op, previous::C, o, legacy) where {C}
    values, give_up = refine(op, previous, o)
    give_up && return previous, true
    if legacy
        return values isa C ? values : C(values), false
    end
    n = size(values, 1)
    0 < n <= o.max_length || throw(DimensionMismatch("custom refinement returned an invalid sample count"))
    T = eltype(C)
    packed = _chebtech_batch_samples(values, n, real(T), T)
    return _chebtech_same_samples(packed, previous)::C, false
end

struct _ChebtechConvergenceResult{R}
    happy::Bool
    cutoff::Int
    tolerance::Union{Nothing,Vector{R}}
end

@noinline function _chebtech_converge_callback(o::ApproximationOptions{R}, ::Type{C}) where {R,C}
    check = (coeffs, values, scale, hscale) -> begin
        context = ConstructionContext(R; hscale, vscale=_chebtech_fit_metadata(values, scale))
        result = o.convergence(coeffs, values, context, o)
        happy, cutoff = result
        tol = length(result) == 2 ? nothing : _chebtech_initial_scale(
            _chebtech_option_tol(R, result[3]), size(coeffs, 2))
        _ChebtechConvergenceResult{R}(happy::Bool, cutoff, tol)
    end
    return _chebtech_batch_callback(check, _ChebtechConvergenceResult{R}, Tuple{C,C,Vector{R},R})
end

_chebtech_numeric_options(o::ApproximationOptions{R,E,_ApproximationMode,_ApproximationMode}) where {R,E} = o
function _chebtech_numeric_options(o::ApproximationOptions{R}) where {R}
    refinement = o.refinement isa _ApproximationMode ? o.refinement : _NestedRefinement
    convergence = o.convergence isa _ApproximationMode ? o.convergence : _StandardConvergence
    return ApproximationOptions(R; rtol=o.rtol, min_samples=o.min_samples, max_length=o.max_length,
        fixed_length=o.fixed_length, extrapolate=o.extrapolate, sample_test=o.sample_test, turbo=o.turbo,
        refinement, convergence)::ApproximationOptions{R,typeof(o.rtol),_ApproximationMode,_ApproximationMode}
end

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

function _chebtech_sample_grid(T::Type{S}, sample, x, skip_endpoints) where {S}
    if T === ChebTech2 && skip_endpoints && length(x) > 1
        return _chebtech_endpoint_values(sample(x[2:end-1]))
    end
    return sample(x)
end

function _chebtech_full_batch(T::Type{S}, callbacks, x, width, skip_endpoints) where {S}
    try
        if T === ChebTech2 && skip_endpoints && length(x) > 1
            return _chebtech_endpoint_values(_chebtech_sample(callbacks, x[2:end-1], width, _ChebtechFullGrid))
        end
        return _chebtech_sample(callbacks, x, width, _ChebtechFullGrid)
    catch err
        err isa _ChebtechResize || rethrow()
        throw(_ChebtechResize(length(x),
            (err.sample_shape[1] + length(x) - err.grid_rows, err.sample_shape[2])))
    end
end

function _chebtech_initial_fit(F::Type{S}, op::O, o::ApproximationOptions{R}, value_type) where {S,O,R}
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

function _chebtech_approximate(F::Type{S}, op::O, o::ApproximationOptions, context, value_type, threading) where {S,O}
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
    R = real(eltype(C))
    sample = _chebtech_sample_callback(op, C, R, Val(false))
    refine = o.refinement isa _ApproximationMode ? nothing :
        _chebtech_refine_callback(o.refinement, op, o, C, false)
    converge = o.convergence isa _ApproximationMode ? nothing : _chebtech_converge_callback(o, C)
    callbacks = _ChebtechFitCallbacks{C,R}(sample, refine, converge, false)
    coeffs, happy, scale, tol, _ = _chebtech_adaptive_fit(F, callbacks, values,
        _chebtech_numeric_options(o), context.hscale, initial_scale, threading)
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

_chebtech_refine_grid(T::Type{S}, callbacks, previous, o::ApproximationOptions{R}) where {S,R} =
    _chebtech_refine_grid(T, callbacks, previous, o.refinement, o.min_samples, o.max_length, o.extrapolate, R)

function _chebtech_refine_grid(T::Type{S}, callbacks, previous, refinement, min_samples, max_length,
                               extrapolate, ::Type{R}) where {S,R}
    n, width = size(previous, 1), size(previous, 2)
    if refinement === _ResamplingRefinement || isempty(previous)
        m, give_up = _chebtech_resampling_size(isempty(previous) ? 0 : n, min_samples, max_length)
        give_up && return previous, true
        x = _chebtech_fit_nodes(T, m, R)
        return _chebtech_full_batch(T, callbacks, x, width, extrapolate), false
    elseif T === ChebTech1
        n < max_length || return previous, true
        m = 3n <= max_length ? 3n : Int(max_length)
        x = _chebtech_fit_nodes(T, m, R)
        m < 3n && return _chebtech_full_batch(T, callbacks, x, width, false), false
        left = _chebtech_sample(callbacks, x[1:3:end-2], width, _ChebtechNestedBatch)
        right = _chebtech_sample(callbacks, x[3:3:end], width, _ChebtechNestedBatch)
        values = _chebtech_interleave_storage(callbacks, previous, m, left, right)
        values[1:3:m, :] = _tomat(left)
        values[2:3:m, :] = _tomat(previous)
        values[3:3:m, :] = _tomat(right)
    else
        if n == 1 && !_chebtech_uses_legacy_grid(callbacks)
            # The one-point native grid is nested in three points.
            m = min(3, max_length)
            (m == 1 || (m == 2 && extrapolate)) && return previous, true
            x = _chebtech_fit_nodes(T, m, R)
            return _chebtech_full_batch(T, callbacks, x, width, extrapolate), false
        end
        m = 2n - 1
        m > max_length && return previous, true
        x = _chebtech_fit_nodes(T, m, R)
        new_samples = _chebtech_sample(callbacks, x[2:2:end-1], width, _ChebtechNestedBatch)
        values = _chebtech_interleave_storage(callbacks, previous, m, new_samples)
        values[1:2:m, :] = _tomat(previous)
        values[2:2:m, :] = _tomat(new_samples)
    end
    return values, false
end

_chebtech_uses_legacy_grid(callbacks::_ChebtechFitCallbacks) = callbacks.legacy
_chebtech_uses_legacy_grid(::_ChebtechLegacySampler) = true

_chebtech_interleave_storage(::_ChebtechFitCallbacks, previous, rows, batches...) =
    similar(previous, rows, Base.tail(size(previous))...)
_chebtech_interleave_storage(::_ChebtechLegacySampler, previous, rows, batches...) =
    Matrix{promote_type(eltype(previous), map(eltype, batches)...)}(undef, rows, size(first(batches), 2))

function _chebtech_sample(sample::_ChebtechLegacySampler, x, width, mode)
    batch = sample(x)
    if sample.strict_shape &&
       (size(batch, 1) != length(x) || (width > 0 && size(batch, 2) != width))
        throw(DimensionMismatch("the callback changed the sample count or component width"))
    end
    return batch
end

function _chebtech_full_batch(T::Type{S}, sample::_ChebtechLegacySampler, x, width, extrapolate) where {S}
    if T === ChebTech2 && extrapolate
        return _chebtech_endpoint_values(_chebtech_sample(sample, x[2:end-1], width, _ChebtechFullGrid))
    end
    return _chebtech_sample(sample, x, width, _ChebtechFullGrid)
end

function _chebtech_refine_legacy(T, sample::_ChebtechLegacySampler, values, pref, mode)
    return _chebtech_refine_grid(T, sample, values, mode, pref.minSamples,
                                 pref.maxLength, T === ChebTech2 && pref.extrapolate, Float64)
end

function _chebtech_interpolation_values(T::Type{S}, values) where {S}
    all(isfinite, values) && return values, nothing, nothing
    return _chebtech_fit_extrapolate(T, values)
end

function _chebtech_fit_extrapolate(T::Type{S}, values::C) where {S,C<:AbstractVecOrMat}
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

_chebtech_fit_weights(T::Type{S}, n, ::Type{Float64}) where {S} = barywts(T, n)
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

function _chebtech_fit_scales!(scales, values, finite_only)
    if size(values, 2) == 1 && length(scales) > 1
        # A legacy resampling replay can keep a broadcast scale row after
        # its sample width shrinks to one. Update every entry from that column.
        s = oftype(first(scales), NaN)
        for v in values
            valid = finite_only ? isfinite(v) : !isnan(v)
            valid && (s = mmax(s, abs(v)))
        end
        scales .= mmax.(scales, s)
        return scales
    end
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
function _chebtech_fit_rtol(tol::Vector{R}, columns) where {R}
    isempty(tol) && throw(ArgumentError("rtol must have at least one entry"))
    return length(tol) == columns ? copy(tol) : fill(mmaximum(tol)::R, columns)
end

@noinline function _chebtech_adaptive_fit(F::Type{S}, callbacks::_ChebtechFitCallbacks{C,R}, values::C,
                                o::ApproximationOptions{R}, hscale::R,
                                running_scale::Vector{R}, threading) where {S,C,R}
    T = _chebtech_series_tech(F)
    width = size(values, 2)
    dimensioned_check = o.convergence === _ClassicConvergence || o.convergence === _StrictConvergence
    rtol = _chebtech_fit_rtol(o.rtol, dimensioned_check ? length(running_scale) : width)
    envelope = R[]
    sample_scale = Vector{R}(undef, width)
    check_scale = similar(running_scale)
    while true
        # Record only finite sampled values before interpolating NaNs or Infs.
        _chebtech_fit_scales!(running_scale, values, true)
        safe, mask_nan, mask_inf = _chebtech_interpolation_values(T, values)
        coeffs = _chebtech_fit_transform(F, callbacks.legacy, safe, Val(true), threading)
        _chebtech_fit_scales!(fill!(sample_scale, R(NaN)), safe, false)
        copyto!(check_scale, running_scale)
        if callbacks.legacy
            # MATLAB's happinessCheck also includes the scale of the current
            # coefficient expansion, obtained by transforming back to values.
            value_check = _chebtech_fit_transform(F, callbacks.legacy, coeffs, Val(false), threading)
            _chebtech_fit_scales!(check_scale, value_check, false)
        else
            check_scale .= mmax.(check_scale, sample_scale)
        end
        happy, cutoff, tol = _chebtech_convergence_check(F, callbacks, coeffs, safe,
            hscale, check_scale, sample_scale, rtol, o, envelope, values)
        if happy && o.sample_test
            # MATLAB normalizes the tolerance width for chopping only.
            sample_tol = callbacks.legacy ? o.rtol : rtol
            happy = _chebtech_sample_test(callbacks, coeffs, hscale, check_scale, sample_scale, sample_tol)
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
        refine = callbacks.refine
        # A custom refiner has the same opaque call boundary as sampling.
        refined, give_up = refine === nothing ?
            _chebtech_refine_grid(T, callbacks, values, o) : refine(values)
        give_up && return coeffs, false, sample_scale, tol, refined
        values = refined
    end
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

function _chebtech_sample_test(callbacks, coeffs, hscale::R, scale, sample_scale, rtol) where {R}
    x = R[-0.357998918959666, 0.036785641195074]
    op_vals = _tomat(_chebtech_sample(callbacks, x, size(coeffs, 2), _ChebtechCheckBatch))
    # MATLAB broadcasts a singleton callback row across both test points.
    nrows = size(op_vals, 1)
    nrows in (1, length(x)) ||
        throw(DimensionMismatch("expected one or two rows from the sample-test callback"))
    c = _tomat(coeffs)
    columns = only(Base.Broadcast.broadcast_shape((axes(c, 2),), (axes(op_vals, 2),), axes(rtol), axes(scale)))
    T = eltype(c)
    for j in columns
        k = min(j, size(c, 2))
        col = view(c, :, k)
        vj = min(j, size(op_vals, 2))
        tol = rtol isa Real ? rtol : rtol[min(j, end)]
        tolerance = sqrt(mmax(eps(R), tol)) * mmax(hscale * sample_scale[k], scale[min(j, end)])
        err = mmax(abs(op_vals[1, vj] - _chebtech_clenshaw_at(x[1], col, T, R)),
                   abs(op_vals[nrows, vj] - _chebtech_clenshaw_at(x[2], col, T, R)))
        err <= tolerance || return false
    end
    return !isempty(columns)
end

function _chebtech_convergence_check(F::Type{S}, callbacks, coeffs, values::C, hscale::R, scale,
                                    sample_scale, rtol, o, envelope, sampled::C=values) where {S,R,C}
    converge = callbacks.converge
    if converge !== nothing
        # These opaque calls invoke the legacy and native convergence hooks.
        result = if converge isa Core.OpaqueClosure{Tuple{C,C,Vector{R},C}}
            converge(coeffs, values, scale, sampled)
        else
            converge(coeffs, values, scale, hscale)
        end
        return result.happy, result.cutoff, result.tolerance
    elseif o.convergence === _StandardConvergence
        return _chebtech_standard_fit(coeffs, hscale, scale, sample_scale, rtol, envelope)
    elseif o.convergence === _ClassicConvergence
        x = _chebtech_fit_nodes(_chebtech_series_tech(F), size(values, 1), R)
        return _chebtech_classic_fit(_tomat(coeffs), _tomat(values), x, hscale, scale, rtol)
    elseif o.convergence === _StrictConvergence
        happy, cutoff = _chebtech_strict_fit(_tomat(coeffs), scale, rtol,
                                            callbacks.legacy)
        return happy, cutoff, rtol
    elseif o.convergence === _LooseConvergence
        cheb_error("CHEBFUN:CHEBTECH:looseCheck:notDone", "This file is not implemented yet.")
    elseif o.convergence === _PlateauConvergence
        return _chebtech_plateau_fit(_tomat(coeffs), scale, sample_scale, rtol)
    end
    error("invalid convergence mode")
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
    for j in eachindex(scale)
        gradient = zero(R)
        k = min(j, m)
        @inbounds for i in 2:n
            gradient = mmax(gradient, abs((v[i, k] - v[i-1, k]) / (x[i] - x[i-1])))
        end
        cond = mmin(eps(hscale) / vscale[j] * gradient, min_prec)
        tol[j] = mmax(mmax(rtol[j], cond), tail_err)
    end

    ac = abs.(c) ./ transpose(vscale)
    all(j -> (mmaximum(view(ac, n-test_length+1:n, j))::R) < tol[j], axes(ac, 2)) ||
        return false, 0, tol
    last_large = findlast(i -> any(j -> ac[i, j] >= tol[j], axes(ac, 2)), 1:n)
    last_large === nothing && return true, 1, tol
    tloc = last_large + 1
    tail = ac[n:-1:tloc, :]
    for j in axes(tail, 2)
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
    if legacy && length(scale) != m
        testing[abs.(c) ./ transpose(scale) .<= transpose(tol)] .= zero(eltype(c))
    else
        for j in 1:m, i in 1:n
            if abs(c[i, j]) / scale[j] <= tol[j]
                testing[i, j] = zero(eltype(c))
            end
        end
    end
    test_length = _chebtech_tail_length(n)
    any(!iszero, view(testing, n-test_length+1:n, :)) && return false, n
    if legacy
        # Keep the signed cutoff of MATLAB's strictCheck implementation.
        return true, _chebtech_strict_cutoff(testing)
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
    requested_tol = isempty(rtol) ? R(NaN) : mmaximum(rtol)::R
    tol = fill(requested_tol, m)
    iszero(mmaximum(sample_scale)) && return true, 1, tol
    any(isinf, sample_scale) && return false, n, tol
    length(scale) == m || throw(DimensionMismatch("the plateau check requires one scale per component"))
    n90 = ceil(Int, 0.90 * n)
    cutoff = 0
    for j in 1:m
        abs_coeffs = abs.(view(c, 1:n90, j))
        vs = mmax(mmaximum(abs_coeffs)::R, scale[j])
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
    rho = mexp(abs(_ol_log(eps(R))) / size(c, 1)) ^ (R(2) / 3)
    K = 4n
    two_pi = R(2pi)
    z = [rho * cis(two_pi * k / K) for k in 0:K-1]
    x = [(zi + inv(zi)) / 2 for zi in z]
    # The callback is erased here, but the contour samples have a fixed layout.
    values = _chebtech_native_sample(op, x, R, Complex{R})::Union{Vector{Complex{R}},Matrix{Complex{R}}}
    Q = C <: AbstractVector ? Vector{Complex{R}} : Matrix{Complex{R}}
    values isa Q && size(values, 2) == size(c, 2) ||
        throw(DimensionMismatch("the callback changed the sample layout on the contour"))
    fourier = _chebtech_fftcols(_tomat(values); threading)
    out = similar(c, n, Base.tail(size(c))...)
    for j in axes(c, 2), k in 1:n
        v = (fourier[k, j] / K) / (rho ^ (k-1))
        out[k, j] = (k == 1 ? 1 : 2) * (T <: Real ? real(v) : v)
    end
    return out
end

# Normalize the ordinary constructor contract, including legacy callbacks.
Base.@nospecializeinfer @noinline function _chebtech_try_adaptive(T::Type{<:ChebTech}, @nospecialize(op), data, pref)
    ref, check = pref.refinementFunction, pref.happinessCheck
    (ref === nothing || check === nothing) && return nothing
    refinement = ref isa Union{AbstractString,Symbol} ? lowercase(String(ref)) : "nested"
    refinement in ("nested", "resampling") || return nothing
    convergence = check isa Union{AbstractString,Symbol} ? lowercase(String(check)) : ""
    custom_check = !(convergence in ("standard", "classic", "strict", "loose", "plateau"))
    custom_refine = !(ref isa Union{AbstractString,Symbol})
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
        sample_test=pref.sampleTest, refinement, convergence=custom_check ? "standard" : convergence)
    value_type = _chebtech_construction_type(data)
    detect_complex = value_type !== ComplexF64 &&
        isfield(data, :_chebfun_detect_complex) && data._chebfun_detect_complex === true
    resize = !(isfield(data, :_chebfun_strict_shape) && data._chebfun_strict_shape === true)
    hooks = custom_refine || custom_check ?
        (custom_refine ? ref : nothing, custom_check ? check : nothing) : nothing
    # Keep option parsing from inferring both storage and scale variants.
    return Base.inferencebarrier(_chebtech_legacy_fit)(T, op, o, Float64(hscale), scale, data, pref,
                                                        Val(value_type), detect_complex, resize, hooks)::T
end

Base.@nospecializeinfer @noinline function _chebtech_legacy_fixed_fit(tech::Type{T}, @nospecialize(op),
        fixed::Int, data, pref, ::Val{S}, detect_complex, resize, threading) where {T<:ChebTech,S}
    # Legacy fixed-length imports accept a different number of samples.
    values = _chebtech_legacy_samples(op, _chebtech_fit_nodes(tech, fixed, Float64), detect_complex, S)
    resize || size(values, 1) == fixed ||
        throw(DimensionMismatch("expected $fixed rows from the fixed-grid callback"))
    values = _chebtech_requested_values(values, S)
    _chebtech_initial_storage!(data, values, S)
    safe = all(isnan, values) ? values : _chebtech_interpolation_values(tech, values)[1]
    c = _chebtech_fit_transform(_chebtech_native_family(tech), true, safe, Val(true), threading)
    return _chebtech_legacy_result(tech, _chebtech_fit_truncate(c, fixed), true, safe, pref, data)
end

Base.@nospecializeinfer @noinline function _chebtech_legacy_fit(tech::Type{T}, @nospecialize(op),
                                                               o, hscale, scale, data, pref,
                                                               storage::Val{S}, detect_complex, resize,
                                                               hooks=nothing) where {T<:ChebTech,S}
    value_type = S
    threading = _execution_threading()
    fixed = o.fixed_length
    if fixed !== nothing
        return Base.inferencebarrier(_chebtech_legacy_fixed_fit)(tech, op, fixed, data, pref,
            storage, detect_complex, resize, threading)::T
    end

    give_up = false
    if hooks !== nothing && hooks[1] !== nothing
        sampler = _ChebtechLegacySampler(op, data)
        values, give_up = refine(tech, op, zeros(0, 0), pref; sampler)
        n = size(values, 1)
    else
        n = _chebtech_resampling_size(0, o.min_samples, o.max_length)[1]
        values = _chebtech_legacy_grid(tech, op, n, o.extrapolate, detect_complex, storage)
    end
    value_type = _chebtech_initial_storage!(data, values, value_type)
    if give_up
        return _chebtech_legacy_result(tech, similar(values, 0, 0), false, values, pref, data)
    end
    detect_complex = detect_complex && value_type !== ComplexF64
    resize || size(values, 1) == n || throw(DimensionMismatch("expected $n rows from the callback"))
    width = size(values, 2)
    dimensioned_check = o.convergence === _ClassicConvergence || o.convergence === _StrictConvergence
    if size(values, 1) != n || (scale isa Vector && length(scale) != width) ||
       (dimensioned_check && o.rtol isa Vector && !(length(o.rtol) in (1, width)))
        # Irregular MATLAB callback layouts retain the legacy compatibility
        # rules at the parser boundary.
        return _chebtech_resume_compat(tech, op, values, copy(data), pref)
    end
    initial_scale = _chebtech_initial_scale(scale, width)
    try
        if S === nothing
            # The initial batch selected the concrete buffer type.
            return Base.inferencebarrier(_chebtech_legacy_attempt)(tech, op, values, o, hscale,
                initial_scale, threading, pref, data, value_type, detect_complex, resize, hooks)::T
        end
        return _chebtech_legacy_attempt(tech, op, values, o, hscale, initial_scale, threading, pref,
                                         data, value_type, detect_complex, resize, hooks)
    catch err
        err isa _ChebtechWiden && value_type === nothing || rethrow()
    end
    # Direct technology callers have no enclosing piecewise attempt.
    return _chebtech_legacy_fit(tech, op, o, hscale, scale, data, pref, Val(ComplexF64), false, resize, hooks)
end

Base.@nospecializeinfer function _chebtech_legacy_grid(T::Type{S}, @nospecialize(op), n::Int,
                                                       extrapolate::Bool, detect_complex::Bool,
                                                       ::Val{V}) where {S,V}
    x = _chebtech_fit_nodes(T, n, Float64)
    sampler = _ChebtechLegacySampler(op, V, detect_complex, false)
    values = _chebtech_sample_grid(T, sampler, x, extrapolate)
    return V === nothing ? values : values::Matrix{V}
end

function _chebtech_requested_values(values::Matrix, value_type)
    if value_type === Float64 && eltype(values) <: Complex
        throw(_ChebtechWiden(isempty(values) ? 0im : first(values)))
    elseif value_type === ComplexF64
        return values isa Matrix{ComplexF64} ? values : Matrix{ComplexF64}(values)
    end
    return values
end

struct _ChebtechRefinementResize{C} <: Exception
    values::C
end

Base.@nospecializeinfer function _chebtech_legacy_hook_packets(::Type{T}, @nospecialize(op),
        ::Type{C}, data, pref, hooks, value_type, detect_complex, resize) where {T,C}
    refine_hook, check_hook = hooks
    refiner = if refine_hook === nothing
        nothing
    else
        sampler = _ChebtechLegacySampler(op, value_type, detect_complex, !resize)
        step = previous -> begin
            values, give_up = refine(T, op, narrowreal(previous), pref; sampler)
            packed = _chebtech_requested_values(values, eltype(C))
            # A legacy custom refiner owns the new grid and can change width.
            # Preserve its output when handing an irregular batch to populate.
            if !give_up && size(packed, 2) != size(previous, 2)
                throw(_ChebtechRefinementResize(packed))
            end
            return packed::C, give_up
        end
        _chebtech_batch_callback(step, Tuple{C,Bool}, Tuple{C})
    end
    converger = if check_hook === nothing
        nothing
    else
        check = (coeffs, values, scale, sampled) -> begin
            f = T()
            setfield!(f, :coeffs, narrowreal(coeffs))
            check_data = copy(data)
            check_data.vscale = rowmat(copy(scale))
            # The legacy extrapolator selects its storage before replacing NaNs or Infs.
            hook_values = eltype(C) <: Complex && all(isreal, sampled) ? real.(values) : values
            happy, cutoff = _chebtech_call_legacy_check(check_hook, f, hook_values, check_data, pref)
            return _ChebtechConvergenceResult{Float64}(happy, happy ? Int(cutoff) : 0, nothing)
        end
        _chebtech_batch_callback(check, _ChebtechConvergenceResult{Float64}, Tuple{C,C,Vector{Float64},C})
    end
    return refiner, converger
end

Base.@nospecializeinfer function _chebtech_legacy_attempt(tech::Type{T}, @nospecialize(op), values::C, o,
                                                         hscale, running_scale, threading,
                                                         pref, data, value_type, detect_complex, resize,
                                                         hooks=nothing) where {T<:ChebTech,C}
    F = _chebtech_native_family(tech)
    sampling = _chebtech_sample_callback(op, C, Float64, Val(true), detect_complex, resize)
    refiner, converger = hooks === nothing ? (nothing, nothing) :
        _chebtech_legacy_hook_packets(tech, op, C, data, pref, hooks, value_type, detect_complex, resize)
    callbacks = _ChebtechFitCallbacks{C,Float64}(sampling, refiner, converger, true)
    while true
        try
            coeffs, happy, _, _, last_values = _chebtech_adaptive_fit(F, callbacks, values,
                o, hscale, running_scale, threading)
            return _chebtech_legacy_result(tech, coeffs, happy, last_values, pref, data)
        catch err
            if err isa _ChebtechRefinementResize{C}
                restart_data = copy(data)
                restart_data.vscale = rowmat(running_scale)
                # A custom refiner that supplies its own incompatible grid
                # returns to the legacy option and callback boundary.
                return Base.inferencebarrier(_chebtech_resume_compat)(tech, op, err.values, restart_data, pref)::T
            end
            err isa _ChebtechResize || rethrow()
            batch = _chebtech_legacy_grid(tech, op, err.grid_rows, o.extrapolate,
                                         detect_complex, Val(eltype(C)))
            size(batch) == err.sample_shape ||
                throw(DimensionMismatch("the callback changed shape when resampling the same grid"))
            rows, width = err.sample_shape
            scale = mmax.(running_scale, zeros(width))
            if rows != err.grid_rows
                restart_data = copy(data)
                restart_data.vscale = rowmat(scale)
                # Compatibility for batches that do not represent this grid.
                return Base.inferencebarrier(_chebtech_resume_compat)(tech, op, batch, restart_data, pref)::T
            end
            running_scale = scale
            values = batch
        end
    end
end

Base.@nospecializeinfer @noinline function _chebtech_resume_compat(::Type{T}, @nospecialize(op),
                                                                 values, data, pref) where {T<:ChebTech}
    f, last_values = _chebtech_legacy_populate(T(), op, data, pref, values)
    obj = f::T
    obj = obj.ishappy ? obj : _chebtech_unhappy(obj, last_values, pref)
    return _chebtech_assemble_fit!(obj, _chebtech_fixed_storage(data))
end

function _chebtech_legacy_result(tech, coeffs, happy, values, pref, data)
    f = tech()
    setfield!(f, :coeffs, coeffs)
    setfield!(f, :ishappy, happy)
    f = happy ? f : _chebtech_unhappy(f, values, pref)
    return _chebtech_assemble_fit!(f, _chebtech_fixed_storage(data))
end

# Apply the legacy storage convention only to an accepted fit.
function _chebtech_assemble_fit!(f::ChebTech, fixed_storage)
    coeffs = f.coeffs
    coeffs = fixed_storage === ComplexF64 ? convert(Matrix{ComplexF64}, coeffs) : narrowreal(coeffs)
    setfield!(f, :coeffs, coeffs)
    return f
end
