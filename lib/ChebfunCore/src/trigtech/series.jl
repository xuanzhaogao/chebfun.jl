struct _TrigTechOwned end

"""
    FourierSeries

A period-two Fourier expansion with complex coefficients in order
`-n÷2 : (n-1)÷2` (using integer division). The first coefficient of an
even-length expansion represents a cosine at the Nyquist frequency.
A vector represents a scalar function and a matrix represents components.
Use `from_values`, `from_coefficients`, or `approximate` to construct a series.
"""
struct FourierSeries{R<:_ChebReal,C<:Union{Vector{Complex{R}},Matrix{Complex{R}}},Q}
    coeffs::C
    kind::Q
    ishappy::Bool
    vscale::Union{R,Vector{R}}
    epslevel::Union{Nothing,R,Vector{R}}

    function FourierSeries(::_TrigTechOwned, c::C, kind::Q, happy, scale, tol) where
            {R,C<:Union{Vector{Complex{R}},Matrix{Complex{R}}},Q}
        return new{R,C,Q}(c, kind, happy, scale, tol)
    end
end

coefficients(f::FourierSeries) = copy(f.coeffs)
ncoefficients(f::FourierSeries) = size(f.coeffs, 1)
ncomponents(f::FourierSeries) = size(f.coeffs, 2)
length(f::FourierSeries) = ncoefficients(f)
isempty(f::FourierSeries) = isempty(f.coeffs)
ishappy(f::FourierSeries) = f.ishappy
vscale(f::FourierSeries{R,C}) where {R,C<:Vector} = f.vscale::R
vscale(f::FourierSeries{R,C}) where {R,C<:Matrix} = copy(f.vscale::Vector{R})
_trigtech_scale_at(f::FourierSeries{R,C}, j) where {R,C<:Vector} = f.vscale::R
_trigtech_scale_at(f::FourierSeries{R,C}, j) where {R,C<:Matrix} = (f.vscale::Vector{R})[j]

eltype(f::FourierSeries) = eltype(typeof(f))
eltype(::Type{FourierSeries{R,C,Q}}) where {R,C,Q} = Q === Val{true} ? R : Complex{R}
isreal(f::FourierSeries) = f.kind === Val(true) || (f.kind isa Vector{Bool} && all(f.kind))

_trigtech_value_kind(::AbstractVecOrMat{<:Real}) = Val(true)
_trigtech_value_kind(::AbstractVector{<:Complex}) = Val(false)
_trigtech_value_kind(x::AbstractMatrix{<:Complex}) = Bool[all(isreal, c) for c in eachcol(x)]
_trigtech_realcol(::Val{R}, j) where {R} = R
_trigtech_realcol(mask::Vector{Bool}, j) = mask[j]

# On the real axis, taking the real part averages each mode with the
# conjugate of its opposite. The mean and Nyquist cosine project directly.
function _trigtech_project_coefficients!(c)
    n = length(c)
    n == 0 && return c
    mid = _trigtech_mid(n)
    c[mid] = real(c[mid])
    iseven(n) && (c[1] = real(c[1]))
    @inbounds for k in 1:(n-1)÷2
        p, q = c[mid+k], conj(c[mid-k])
        if p != q
            z = p / 2 + q / 2
            c[mid+k], c[mid-k] = z, conj(z)
        end
    end
    return c
end

function _trigtech_projected_column(c, project)
    return project && !isempty(c) && !_trigtech_conjugate_modes(c) ?
        _trigtech_project_coefficients!(copy(c)) : c
end

function ==(f::FourierSeries, g::FourierSeries)
    size(f.coeffs) == size(g.coeffs) && f.coeffs == g.coeffs || return false
    (eltype(f) <: Real) == (eltype(g) <: Real) || return false
    return all(j -> _trigtech_realcol(f.kind, j) == _trigtech_realcol(g.kind, j), 1:ncomponents(f))
end

function show(io::IO, f::FourierSeries)
    print(io, "FourierSeries{", eltype(f), "}(", length(f), " coefficients, ",
          ncomponents(f), f.coeffs isa Vector ? " scalar output)" : " components)")
end
show(io::IO, ::MIME"text/plain", f::FourierSeries) = show(io, f)

function _trigtech_from_data(c, kind, samples, happy, scale, tol, budget)
    metadata_scale = if scale === nothing
        v = samples === nothing ? _trigtech_samplevalues(c, kind, budget) : samples
        _chebtech_sample_scale(v)
    else
        _chebtech_metadata(c, scale, :vscale)
    end
    metadata_tol = tol === nothing ? nothing : _chebtech_metadata(c, tol, :epslevel)
    return FourierSeries(_TrigTechOwned(), c, kind, happy, metadata_scale, metadata_tol)
end

_trigtech_output_kind(c, kind::Bool) = Val(kind)
_trigtech_output_kind(c, kind::Union{Val{true},Val{false}}) = kind
function _trigtech_output_kind(c::AbstractMatrix, kind::AbstractVector{Bool})
    length(kind) == size(c, 2) || throw(DimensionMismatch("expected a reality flag per component"))
    return Vector{Bool}(kind)
end

"""
    from_coefficients(FourierSeries, coeffs; real_output=false, ishappy,
                      vscale, epslevel, execution)

Copy centered coefficients into a Fourier series. Coefficients with zero
imaginary parts can still represent a complex-valued expansion. Specify
`real_output=true` (or `Val(true)` for a statically known output type)
for a real-valued expansion, or pass a Boolean vector to mark the real
columns of a component series. At complex coordinates, evaluate the
complex continuation of the given coefficients.
"""
function from_coefficients(::Type{FourierSeries}, c::AbstractVecOrMat{T};
                           real_output=Val(false), ishappy::Bool=!isempty(c), vscale=nothing,
                           epslevel=nothing, execution::ExecutionOptions=ExecutionOptions()) where {T<:_R2RNumber}
    _chebtech_check_shape(c)
    kind = _trigtech_output_kind(c, real_output)
    return _trigtech_from_data(Array{Complex{real(T)}}(c), kind, nothing, ishappy,
                               vscale, epslevel, _execution_budget(execution))
end

FourierSeries(c::AbstractVecOrMat, happy::Bool, scale, tol=nothing; real_output=Val(false)) =
    from_coefficients(FourierSeries, c; real_output, ishappy=happy, vscale=scale, epslevel=tol)

"""
    from_values(FourierSeries, values; ishappy, vscale, epslevel, execution)

Construct a period-two expansion from samples at equispaced nodes in
`[-1, 1)`. Preserve the sample precision and the vector or matrix shape.
In a complex matrix, project columns of real samples to real values on
the real axis.
"""
function from_values(::Type{FourierSeries}, x::AbstractVecOrMat{T};
                     ishappy::Bool=!isempty(x), vscale=nothing, epslevel=nothing,
                     execution::ExecutionOptions=ExecutionOptions()) where {T<:_R2RNumber}
    _chebtech_check_shape(x)
    budget = _execution_budget(execution)
    c = _trigtech_transform(x, Val(true), budget)
    return _trigtech_from_data(c, _trigtech_value_kind(x), x, ishappy, vscale, epslevel, budget)
end

_trigtech_project(z, kind, j, ::Type{T}, ::Type{X}) where {T,X<:Complex} = T(z)
_trigtech_project(z, kind, j, ::Type{T}, ::Type{X}) where {T,X<:Real} =
    _trigtech_realcol(kind, j) ? T(real(z)) : T(z)

function _trigtech_native_inverse(c::AbstractVecOrMat{Complex{R}}, budget) where {R}
    values = _trigtech_transform(c, Val(false), budget)
    if size(c, 1) > 1
        # Use the same evaluation as cumsum at the anchor. The inverse FFT
        # can introduce roundoff here even when the phases are exactly ±1.
        for j in axes(c, 2)
            values[1, j] = _trigtech_at(-one(R), view(c, :, j))
        end
    end
    return values
end

_trigtech_samplevalues(c, ::Val{true}, budget) = real.(_trigtech_native_inverse(c, budget))
_trigtech_samplevalues(c, ::Val{false}, budget) = _trigtech_native_inverse(c, budget)
function _trigtech_samplevalues(c, kind::Vector{Bool}, budget)
    values = _trigtech_native_inverse(c, budget)
    for j in axes(values, 2)
        kind[j] || continue
        @inbounds @simd for i in axes(values, 1)
            values[i, j] = real(values[i, j])
        end
    end
    return values
end

"""Return a new array of samples at the series' equispaced nodes."""
samplevalues(f::FourierSeries; execution::ExecutionOptions=ExecutionOptions()) =
    _trigtech_samplevalues(f.coeffs, f.kind, _execution_budget(execution))

function _trigtech_resize(c::AbstractVecOrMat{T}, n) where {T}
    old = size(c, 1)
    out = zeros(T, n, Base.tail(size(c))...)
    (old == 0 || n == 0) && return out
    if n == old
        return copyto!(out, c)
    end
    src0, dst0 = _trigtech_mid(old), _trigtech_mid(n)
    lo, hi = max(1-src0, 1-dst0), min(old-src0, n-dst0)
    for (dest, src) in zip(eachcol(out), eachcol(c))
        copyto!(dest, dst0+lo, src, src0+lo, hi-lo+1)
        if n > old && iseven(old)
            dest[dst0-src0+1] = src[1] / 2
            dest[dst0+src0-1] = src[1] / 2
        elseif n < old && iseven(n)
            dest[1] += src[src0+dst0-1]
        end
    end
    return out
end

_trigtech_copy_kind(kind::Val) = kind
_trigtech_copy_kind(kind::Vector{Bool}) = copy(kind)

function resize_series(f::FourierSeries, n::Integer; execution::ExecutionOptions=ExecutionOptions())
    n >= 0 || throw(ArgumentError("coefficient count must be nonnegative"))
    n == length(f) && return f
    padding = n > length(f)
    return _trigtech_from_data(_trigtech_resize(f.coeffs, n), _trigtech_copy_kind(f.kind),
        nothing, f.ishappy, padding ? f.vscale : nothing, padding ? f.epslevel : nothing,
        _execution_budget(execution))
end

"""
    chop_index(f::FourierSeries, tol=eps(R); workspace=nothing)

Find the centered Fourier length to retain using the paired magnitudes
of opposite frequencies. A component series returns one length per column.
An optional real workspace must hold `2 * (length(f) ÷ 2) + 1` entries.
"""
function chop_index(f::FourierSeries{R,C}, tol::Real=eps(R); workspace=nothing) where {R,C}
    n = length(f)
    count = 2(n ÷ 2) + 1
    paired = Vector{R}(undef, count)
    work = workspace === nothing ? similar(paired) : workspace
    work isa AbstractVector{R} || throw(ArgumentError("expected a $R envelope workspace"))
    Base.require_one_based_indexing(work)
    length(work) >= count || throw(DimensionMismatch("chop workspace is too short"))
    Base.mightalias(work, f.coeffs) && throw(ArgumentError("workspace aliases coefficients"))
    T = R(tol)
    if C <: Vector
        return _trigtech_chop_column(f.coeffs, T, paired, work, n)
    end
    return Int[_trigtech_chop_column(c, T, paired, work, n) for c in eachcol(f.coeffs)]
end

function _trigtech_chop_column(c, tol::R, paired, work, n) where {R}
    n == 0 && return 0
    _trigtech_pair_magnitudes!(paired, c, n)
    cutoff = _chebtech_chop_index(paired, tol, work, R)
    return cutoff < n ? 2(cutoff ÷ 2)+1 : n
end

function FourierSeries(f::TrigTech)
    c = f.coeffs
    m = size(c, 2)
    a = Matrix{ComplexF64}(c)
    if m == 1
        kind = Val(only(f.isReal))
        data = vec(a)
    else
        kind = all(f.isReal) ? Val(true) : copy(f.isReal)
        data = a
    end
    return _trigtech_from_data(data, kind, nothing, f.ishappy, nothing, nothing,
                              _execution_budget(ExecutionOptions()))
end

function TrigTech(f::FourierSeries)
    c = Matrix{ComplexF64}(_tomat(f.coeffs))
    flags = Bool[_trigtech_realcol(f.kind, j) for j in 1:ncomponents(f)]
    for j in axes(c, 2)
        flags[j] && _trigtech_project_coefficients!(view(c, :, j))
    end
    c = narrowreal(c)
    v = _tt_realcols(coeffs2vals(TrigTech, c), flags)
    return TrigTech(v, c, f.ishappy, flags)
end
