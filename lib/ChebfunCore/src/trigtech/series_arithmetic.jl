_trigtech_operand_kind(a::Number) = Val(a isa Real)
_trigtech_operand_kind(f::FourierSeries) = f.kind
_trigtech_operand_type(a::Number) = typeof(a)
_trigtech_operand_type(f::FourierSeries) = eltype(f)
_trigtech_operand_width(a::Number) = 1
_trigtech_operand_width(f::FourierSeries) = ncomponents(f)
_trigtech_operand_scalar(a::Number) = true
_trigtech_operand_scalar(f::FourierSeries) = f.coeffs isa Vector

_trigtech_intersect_kind(a::Val{A}, b::Val{B}, m) where {A,B} = Val(A && B)
_trigtech_broadcast_realcol(kind::Val, j) = _trigtech_realcol(kind, j)
_trigtech_broadcast_realcol(kind::Vector{Bool}, j) =
    !isempty(kind) && kind[length(kind) == 1 ? 1 : j]

function _trigtech_intersect_kind(a, b, m)
    return Bool[_trigtech_broadcast_realcol(a, j) && _trigtech_broadcast_realcol(b, j) for j in 1:m]
end

function _trigtech_binary_shape(f, g)
    a, b = _trigtech_operand_width(f), _trigtech_operand_width(g)
    if a != b && a != 1 && b != 1 && a != 0 && b != 0
        throw(DimensionMismatch("incompatible numbers of Fourier components"))
    end
    return _trigtech_operand_scalar(f) && _trigtech_operand_scalar(g) ? () : (max(a,b),)
end

_trigtech_has_samples(x::Number) = true
_trigtech_has_samples(f::FourierSeries) = !isempty(f)
_trigtech_arith_happy(x::Number) = true
_trigtech_arith_happy(f::FourierSeries) = f.ishappy
_trigtech_degree(x::Number) = 0
_trigtech_degree(f::FourierSeries) = size(f.coeffs, 1) ÷ 2

function _trigtech_arith_type(a, b)
    T = promote_type(_trigtech_operand_type(a), _trigtech_operand_type(b))
    T <: _R2RNumber || throw(ArgumentError("unsupported Fourier value type $T"))
    return real(T)
end

_trigtech_pad_operand(x::Number, n, ::Type{R}) where {R} = x
_trigtech_pad_operand(f::FourierSeries, n, ::Type{R}) where {R} =
    _trigtech_resize(Array{Complex{R}}(f.coeffs), n)

# Preserve the continuation of columns that still project at real points.
function _trigtech_project_promoted!(c, source_kind, result_kind)
    for (j, col) in enumerate(eachcol(c))
        if _trigtech_realcol(source_kind, j) && !_trigtech_realcol(result_kind, j)
            _trigtech_project_coefficients!(col)
        end
    end
    return c
end

function _trigtech_add(op, f, g)
    shape = _trigtech_binary_shape(f, g)
    R = _trigtech_arith_type(f, g)
    kind = _trigtech_intersect_kind(_trigtech_operand_kind(f), _trigtech_operand_kind(g), prod(shape))
    budget = _execution_budget(ExecutionOptions())
    happy = _trigtech_arith_happy(f) && _trigtech_arith_happy(g)
    if !_trigtech_has_samples(f) || !_trigtech_has_samples(g)
        return _trigtech_from_data(zeros(Complex{R}, 0, shape...), kind, nothing, false, nothing, nothing, budget)
    end
    n = if f isa FourierSeries && g isa FourierSeries
        length(f) == length(g) ? length(f) : 2max(_trigtech_degree(f), _trigtech_degree(g))+1
    else
        length(f isa FourierSeries ? f : g)
    end
    a = _trigtech_pad_operand(f, n, R)
    b = _trigtech_pad_operand(g, n, R)
    if a isa Number
        _trigtech_project_promoted!(b, g.kind, kind)
        c = op === (+) ? b : -b
        view(c, _trigtech_mid(n), :) .+= a
    elseif b isa Number
        c = _trigtech_project_promoted!(a, f.kind, kind)
        view(c, _trigtech_mid(n), :) .= op.(view(c, _trigtech_mid(n), :), b)
    else
        c = similar(a, (n, shape...))
        for j in axes(c, 2)
            project = !_trigtech_realcol(kind, j)
            u = _trigtech_projected_column(view(a, :, min(j, size(a, 2))),
                                         project && _trigtech_broadcast_realcol(f.kind, j))
            v = _trigtech_projected_column(view(b, :, min(j, size(b, 2))),
                                         project && _trigtech_broadcast_realcol(g.kind, j))
            view(c, :, j) .= op.(u, v)
        end
    end
    return _trigtech_from_data(c, kind, nothing, happy, nothing, nothing, budget)
end

+(f::FourierSeries) = f
-(f::FourierSeries) = _trigtech_result(f, -f.coeffs)
+(f::FourierSeries, g::Union{FourierSeries,Number}) = _trigtech_add(+, f, g)
+(f::Number, g::FourierSeries) = _trigtech_add(+, f, g)
-(f::FourierSeries, g::Union{FourierSeries,Number}) = _trigtech_add(-, f, g)
-(f::Number, g::FourierSeries) = _trigtech_add(-, f, g)

function _trigtech_scalar_arithmetic(op, f, a)
    R = _trigtech_arith_type(f, a)
    kind = _trigtech_intersect_kind(f.kind, _trigtech_operand_kind(a), ncomponents(f))
    c = if op === (/) && !isempty(f) && (iszero(a) || isnan(a))
        fill(Complex{R}(NaN), 1, Base.tail(size(f.coeffs))...)
    else
        c = _trigtech_project_promoted!(Array{Complex{R}}(f.coeffs), f.kind, kind)
        c .= op.(c, a)
    end
    return _trigtech_from_data(c, kind, nothing, f.ishappy, nothing, nothing, _execution_budget(ExecutionOptions()))
end

*(f::FourierSeries, a::Number) = _trigtech_scalar_arithmetic(*, f, a)
*(a::Number, f::FourierSeries) = f * a
/(f::FourierSeries, a::Number) = _trigtech_scalar_arithmetic(/, f, a)

function _trigtech_product(f, g)
    shape = _trigtech_binary_shape(f, g)
    R = _trigtech_arith_type(f, g)
    kind = _trigtech_intersect_kind(f.kind, g.kind, prod(shape))
    budget = _execution_budget(ExecutionOptions())
    if isempty(f) || isempty(g)
        return _trigtech_from_data(zeros(Complex{R}, 0, shape...), kind, nothing, false, nothing, nothing, budget)
    end
    n = 2(_trigtech_degree(f) + _trigtech_degree(g)) + 1
    a = _trigtech_samplevalues(_trigtech_pad_operand(f, n, R), f.kind, budget)
    b = _trigtech_samplevalues(_trigtech_pad_operand(g, n, R), g.kind, budget)
    v = a .* b
    c = _trigtech_transform(v, Val(true), budget)
    return _trigtech_from_data(c, kind, v, f.ishappy && g.ishappy, nothing, nothing, budget)
end

_trigtech_widen(a::Number, ::Type{R}) where {R} = a isa Real ? R(a) : Complex{R}(a)
function _trigtech_widen(f::FourierSeries, ::Type{R}) where {R}
    c = Array{Complex{R}}(f.coeffs)
    return FourierSeries(_TrigTechOwned(), c, f.kind, f.ishappy,
                         _chebtech_metadata(c, f.vscale, :vscale), nothing)
end

_trigtech_quotient_samples(a::Number, x, budget) = a

function _trigtech_quotient_samples(f::FourierSeries{R,C}, x, budget) where {R,C}
    n = length(x) - 1
    if n >= length(f) && isone(last(x)) && _trigtech_is_grid(view(x, 1:n), n, R)
        c = _trigtech_resize(f.coeffs, n)
        values = _trigtech_samplevalues(c, f.kind, budget)
        return C <: Vector ? [values; first(values)] : [values; view(values, 1:1, :)]
    end
    dims = C <: Vector ? (length(x),) : (length(x), ncomponents(f))
    dest = Array{eltype(f)}(undef, dims)
    return _trigtech_evaluate!(dest, x, f, nothing, R, budget)
end

function _trigtech_quotient(f, g)
    shape = _trigtech_binary_shape(f, g)
    R = _trigtech_arith_type(f, g)
    kind = _trigtech_intersect_kind(_trigtech_operand_kind(f), g.kind, prod(shape))
    budget = _execution_budget(ExecutionOptions())
    if !_trigtech_has_samples(f) || isempty(g)
        return _trigtech_from_data(zeros(Complex{R}, 0, shape...), kind, nothing, false, nothing, nothing, budget)
    end
    a, b = _trigtech_widen(f, R), _trigtech_widen(g, R)
    op = VecOp(x -> _trigtech_quotient_samples(a, x, budget) ./ _trigtech_quotient_samples(b, x, budget))
    T = kind === Val(true) ? R : Complex{R}
    n = max(17, 2max(_trigtech_degree(f), _trigtech_degree(g))+2)
    options = ApproximationOptions(FourierSeries, R; min_samples=n, refinement=:resampling)
    fit = _trigtech_approximate(op, options, ConstructionContext(R), T, budget)
    c = reshape(fit.coeffs, length(fit), shape...)
    return FourierSeries(_TrigTechOwned(), c, kind, fit.ishappy, fit.vscale, fit.epslevel)
end

# Share the compatibility broadcast dispatch, with native ownership and shape.
Base.BroadcastStyle(::Type{<:FourierSeries}) = ChebStyle()
Base.broadcastable(f::FourierSeries) = f
plus(f::FourierSeries, g::Union{Number,FourierSeries}) = f + g
plus(f::Number, g::FourierSeries) = f + g
minus(f::FourierSeries, g::Union{Number,FourierSeries}) = f - g
minus(f::Number, g::FourierSeries) = f - g
uminus(f::FourierSeries) = -f
times(f::FourierSeries, a::Number) = f * a
times(a::Number, f::FourierSeries) = a * f
times(f::FourierSeries, g::FourierSeries) = _trigtech_product(f, g)
rdivide(f::FourierSeries, a::Number) = f / a
rdivide(f::Union{Number,FourierSeries}, g::FourierSeries) = _trigtech_quotient(f, g)
