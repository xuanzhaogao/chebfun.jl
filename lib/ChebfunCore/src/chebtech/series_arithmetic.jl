# Native Chebyshev series arithmetic. Layout is selected by the coefficient
# containers, including the one-column component case.

function _chebtech_arith_type(::Type{T}, ::Type{S}) where {T,S}
    V = promote_type(T, S)
    V <: _R2RNumber || throw(ArgumentError("unsupported Chebyshev coefficient type $V"))
    return V
end

_chebtech_arith_layout(c, f, g) = c
_chebtech_arith_layout(c, f::Vector, g::Vector) = vec(c)

function _chebtech_arith_result(f, c, happy, threading)
    return _chebtech_series_from_data(_chebtech_family(f), c, nothing, happy,
                                     nothing, nothing, threading)
end

function _chebtech_arith_empty(f, g, ::Type{T}, threading) where {T}
    c = zeros(T, 0, max(ncomponents(f), ncomponents(g)))
    return _chebtech_arith_result(f, _chebtech_arith_layout(c, f.coeffs, g.coeffs), false, threading)
end

function _chebtech_series_add(op, f, g)
    threading = _execution_threading()
    T = _chebtech_arith_type(eltype(f), eltype(g))
    (isempty(f.coeffs) || isempty(g.coeffs)) && return _chebtech_arith_empty(f, g, T, threading)
    c = _chebtech_add_coefficients(op, _tomat(f.coeffs), _tomat(g.coeffs))
    return _chebtech_arith_result(f, _chebtech_arith_layout(c, f.coeffs, g.coeffs),
                                 f.ishappy && g.ishappy, threading)
end

function _chebtech_series_shift(op, f, a::Number)
    threading = _execution_threading()
    T = _chebtech_arith_type(eltype(f), typeof(a))
    c = _chebtech_shift_coefficients(op, _tomat(f.coeffs), a, T)
    return _chebtech_arith_result(f, _chebtech_arith_layout(c, f.coeffs, f.coeffs), f.ishappy, threading)
end

+(f::_ChebyshevSeries) = f
-(f::_ChebyshevSeries) = _chebtech_arith_result(f, -f.coeffs, f.ishappy,
                                              _execution_threading())
+(f::_ChebyshevSeries, a::Number) = _chebtech_series_shift(+, f, a)
+(a::Number, f::_ChebyshevSeries) = f + a
-(f::_ChebyshevSeries, a::Number) = _chebtech_series_shift(-, f, a)
-(a::Number, f::_ChebyshevSeries) = (-f) + a

function *(f::_ChebyshevSeries, a::Number)
    T = _chebtech_arith_type(eltype(f), typeof(a))
    c = _chebtech_mult_coefficients(_tomat(f.coeffs), a)
    return _chebtech_arith_result(f, _chebtech_arith_layout(c::Matrix{T}, f.coeffs, f.coeffs),
                                 f.ishappy, _execution_threading())
end
*(a::Number, f::_ChebyshevSeries) = f * a

function /(f::_ChebyshevSeries, d::Number)
    T = _chebtech_arith_type(eltype(f), typeof(d))
    c = if !isempty(f.coeffs) && (iszero(d) || isnan(d))
        fill(T(NaN), 1, ncomponents(f))
    else
        _chebtech_divide_coefficients(_tomat(f.coeffs), d)::Matrix{T}
    end
    return _chebtech_arith_result(f, _chebtech_arith_layout(c, f.coeffs, f.coeffs),
                                 f.ishappy, _execution_threading())
end

function _chebtech_series_product(f, g)
    threading = _execution_threading()
    T = _chebtech_arith_type(eltype(f), eltype(g))
    (isempty(f.coeffs) || isempty(g.coeffs)) && return _chebtech_arith_empty(f, g, T, threading)
    _chebtech_arith_width(f.coeffs, g.coeffs)
    happy = f.ishappy && g.ishappy
    c = _chebtech_product_coefficients(_chebtech_family(f), _tomat(f.coeffs), _tomat(g.coeffs),
                                      happy, threading; bound_tail=true)
    c = c isa Matrix{T} ? c : Matrix{T}(T <: Real ? real.(c) : c)
    return _chebtech_arith_result(f, _chebtech_arith_layout(c::Matrix{T}, f.coeffs, g.coeffs),
                                 happy, threading)
end

# Chebtech compose samples the numerator and denominator by padding their
# coefficients and transforming on the refinement grid. With nested
# second-kind refinement only the ratio at the new nodes is needed.
struct _ChebQuotientRefinement{F,A,B,T}
    family::Type{F}
    numerator::A
    denominator::B
    value_type::Type{T}
    threading::Bool
end

_chebtech_quotient_grid(a::Number, F, n, threading) = a
function _chebtech_quotient_grid(c::AbstractMatrix, T::Type{<:ChebTech}, n, threading)
    data = _chebtech_pad_columns(c, n, size(c, 2))
    return _chebtech_legacy_fit_transform(T, data, Val(false), threading)
end
function _chebtech_quotient_grid(c::AbstractVecOrMat, F, n, threading)
    data = _chebtech_pad_columns(_tomat(c), n, size(c, 2))
    v = _chebtech_series_transform(F, data, Val(false), threading)
    return _chebtech_arith_layout(v, c, c)
end

_chebtech_quotient_middle(a::Number) = a
_chebtech_quotient_middle(a::AbstractVector) = view(a, 2:2:length(a)-1)
_chebtech_quotient_middle(a::AbstractMatrix) = view(a, 2:2:size(a, 1)-1, :)

function (ref::_ChebQuotientRefinement)(op, previous, options)
    nprev = previous === nothing ? 0 : size(previous, 1)
    nested = ref.family in (Chebyshev2, ChebTech2) && nprev > 1
    n, done = if nested
        rows = 2nprev - 1
        rows, rows > options.max_length
    else
        _chebtech_resampling_size(nprev, options.min_samples, options.max_length)
    end
    done && return previous, true
    v = _chebtech_quotient_grid(ref.numerator, ref.family, n, ref.threading)
    w = _chebtech_quotient_grid(ref.denominator, ref.family, n, ref.threading)
    if nested
        next = _chebtech_quotient_middle(v) ./ _chebtech_quotient_middle(w)
        return _chebtech_quotient_interleave(previous, next, n, ref.value_type), false
    end
    return _chebtech_quotient_pack(v ./ w, ref.value_type), false
end

_chebtech_quotient_pack(data, ::Type{Nothing}) = narrowreal(data)
_chebtech_quotient_pack(data::AbstractArray{T}, ::Type{T}) where {T<:_R2RNumber} = data
_chebtech_quotient_pack(data, ::Type{T}) where {T} = T.(data)

_chebtech_quotient_interleave(previous, next, n, ::Type{Nothing}) =
    narrowreal(_interleave(previous, next, n))
function _chebtech_quotient_interleave(previous, next, n, ::Type)
    values = similar(previous, n, Base.tail(size(previous))...)
    @views _tomat(values)[1:2:n, :] .= _tomat(previous)
    @views _tomat(values)[2:2:n-1, :] .= _tomat(next)
    return values
end

# Reuse the legacy fit across quotient operands and technology kinds. The
# refinement still specializes on the coefficient storage for grid evaluation.
struct _ChebtechLegacyQuotientRefinement
    refinement::_ChebQuotientRefinement
end

function (ref::_ChebtechLegacyQuotientRefinement)(op, previous, options)
    return Base.inferencebarrier(ref.refinement)(op, previous, options)
end

function _chebtech_refine_custom(sample::_ChebtechLegacySampler, previous,
                                 o::ApproximationOptions{R,E,_ChebtechLegacyQuotientRefinement}) where {R,E}
    return o.refinement(sample.op, previous, o)
end

function _chebtech_legacy_quotient(T, a, b, n)
    threading = _execution_threading()
    # The ordinary composition contract can use the typed refinement loop.
    # Keep the compatibility transform grouping, real narrowing and checks.
    ref = _ChebtechLegacyQuotientRefinement(_ChebQuotientRefinement(T, a, b, Nothing, threading))
    o = ApproximationOptions(; refinement=ref, min_samples=n, sample_test=false)
    values, _ = ref(/, nothing, o)
    sample = _ChebtechLegacySampler(/)
    c, happy, _, _, last_values = _chebtech_adaptive_fit(_chebtech_native_family(T), sample, values,
        o, 1.0, zeros(size(values, 2)), threading)
    f = T()
    _chebtech_set_arith_coeffs!(f, c)
    f.ishappy = happy
    return happy ? f : _chebtech_unhappy(f, last_values, o)
end

function _chebtech_quotient(F, a, b, n, ::Type{T}, threading) where {T}
    R = real(T)
    # Evaluate on the refinement grid at the precision of the fit. Keep
    # real operands real to retain their real transform path.
    numerator = _chebtech_quotient_precision(a, R)
    denominator = _chebtech_quotient_precision(b, R)
    refine = _ChebQuotientRefinement(F, numerator, denominator, T, threading)
    options = ApproximationOptions(R; refinement=refine, min_samples=n, sample_test=false)
    result = _chebtech_approximate(F, identity, options, ConstructionContext(R), T, threading)
    # The concrete numerator/denominator layouts determine the shape before
    # the first adaptive sample. Keep that invariant visible to inference.
    return _chebtech_quotient_result(F, result, a, b, T)
end

_chebtech_quotient_precision(a::Number, ::Type) = a
function _chebtech_quotient_precision(c::AbstractVecOrMat{T}, ::Type{R}) where {T,R}
    P = promote_type(T, R)
    return T === P ? c : P.(c)
end

function _chebtech_quotient_result(::Type{F}, result, a, b, ::Type{T}) where {F,T}
    return result::F{T,Matrix{T},real(T),Vector{real(T)}}
end
function _chebtech_quotient_result(::Type{F}, result, a::Union{Number,Vector}, b::Vector, ::Type{T}) where {F,T}
    return result::F{T,Vector{T},real(T),real(T)}
end

function _chebtech_series_quotient(f, g)
    threading = _execution_threading()
    T = _chebtech_arith_type(eltype(f), eltype(g))
    (isempty(f.coeffs) || isempty(g.coeffs)) && return _chebtech_arith_empty(f, g, T, threading)
    _chebtech_arith_width(f.coeffs, g.coeffs)
    return _chebtech_quotient(_chebtech_family(f), f.coeffs, g.coeffs, max(17, length(f), length(g)),
                             T, threading)
end

function rdivide(a::Number, f::_ChebyshevSeries)
    threading = _execution_threading()
    T = _chebtech_arith_type(eltype(f), typeof(a))
    if isempty(f.coeffs)
        return _chebtech_arith_empty(f, f, T, threading)
    end
    return _chebtech_quotient(_chebtech_family(f), a, f.coeffs, max(17, length(f)), T, threading)
end

for F in (Chebyshev1, Chebyshev2)
    @eval begin
        +(f::$F, g::$F) = _chebtech_series_add(+, f, g)
        -(f::$F, g::$F) = _chebtech_series_add(-, f, g)
        times(f::$F, g::$F) = _chebtech_series_product(f, g)
        rdivide(f::$F, g::$F) = _chebtech_series_quotient(f, g)
    end
end

# Eager dotted arithmetic, just as for the compatibility technologies.
Base.BroadcastStyle(::Type{<:_ChebyshevSeries}) = ChebStyle()
Base.broadcastable(f::_ChebyshevSeries) = f
plus(f::_ChebyshevSeries, g::Union{Number,_ChebyshevSeries}) = f + g
plus(f::Number, g::_ChebyshevSeries) = f + g
minus(f::_ChebyshevSeries, g::Union{Number,_ChebyshevSeries}) = f - g
minus(f::Number, g::_ChebyshevSeries) = f - g
uminus(f::_ChebyshevSeries) = -f
times(f::_ChebyshevSeries, a::Number) = f * a
times(a::Number, f::_ChebyshevSeries) = a * f
rdivide(f::_ChebyshevSeries, a::Number) = f / a
