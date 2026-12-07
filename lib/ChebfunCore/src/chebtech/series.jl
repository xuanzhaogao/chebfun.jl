const _ChebReal = Union{Float32,Float64}
abstract type _ChebyshevSeries{T,C,R,S} end
struct _ChebyshevOwned end

for (family, kind) in ((:Chebyshev1, "first"), (:Chebyshev2, "second"))
    @eval begin
        @doc """
            $($family)

        A Chebyshev expansion on `[-1, 1]` with samples at $($kind)-kind points.
        Coefficient vectors represent scalar outputs and matrices represent
        flat components. Use [`from_values`](@ref) or
        [`from_coefficients`](@ref) to construct a series from numeric data.
        """
        struct $family{T<:_R2RNumber,C<:Union{Vector{T},Matrix{T}},R<:_ChebReal,S<:Union{R,Vector{R}}} <:
               _ChebyshevSeries{T,C,R,S}
            coeffs::C
            ishappy::Bool
            vscale::S
            epslevel::Union{Nothing,S}

            function $family(::_ChebyshevOwned, c::C, happy::Bool, scale::S,
                             tol::Union{Nothing,S}, ::Type{R}) where {T,C<:Union{Vector{T},Matrix{T}},R,S}
                return new{T,C,R,S}(c, happy, scale, tol)
            end
        end

        $family(c::AbstractVecOrMat, ishappy::Bool, scale, epslevel=nothing) =
            from_coefficients($family, c; ishappy, vscale=scale, epslevel)
    end
end

_chebtech_family(::Chebyshev1) = Chebyshev1
_chebtech_family(::Chebyshev2) = Chebyshev2

"""Return a copy of the stored Chebyshev coefficients in native output shape."""
coefficients(f::_ChebyshevSeries) = copy(f.coeffs)
"""Return the number of coefficient rows of the series."""
ncoefficients(f::_ChebyshevSeries) = size(f.coeffs, 1)
Base.length(f::_ChebyshevSeries) = ncoefficients(f)
"""Return the number of scalar outputs."""
ncomponents(f::_ChebyshevSeries) = size(f.coeffs, 2)
Base.eltype(::_ChebyshevSeries{T}) where {T} = T
Base.eltype(::Type{<:_ChebyshevSeries{T}}) where {T} = T
vscale(f::_ChebyshevSeries) = copy(f.vscale)
ishappy(f::_ChebyshevSeries) = f.ishappy

Base.:(==)(f::_ChebyshevSeries, g::_ChebyshevSeries) =
    _chebtech_family(f) === _chebtech_family(g) &&
    ndims(f.coeffs) == ndims(g.coeffs) &&
    (eltype(f) <: Complex) == (eltype(g) <: Complex) && f.coeffs == g.coeffs

function Base.show(io::IO, f::_ChebyshevSeries)
    print(io, nameof(_chebtech_family(f)), '{', eltype(f), "}(",
          length(f), " coefficients, ", ncomponents(f),
          f.coeffs isa Vector ? " scalar output)" : " components)")
end
Base.show(io::IO, ::MIME"text/plain", f::_ChebyshevSeries) = show(io, f)

function _chebtech_check_shape(c::AbstractVecOrMat)
    size(c, 2) == 0 && size(c, 1) != 0 &&
        throw(DimensionMismatch("a series with coefficients needs at least one component"))
    return nothing
end

function _chebtech_check_metadata(x::Real, ::Type{R}, name) where {R}
    y = R(x)
    # Infinite sampled scales are meaningful when the input contains infinities.
    x >= 0 && y >= 0 && (name === :vscale || isfinite(y)) ||
        throw(ArgumentError("$name must be nonnegative and epslevel must be finite"))
    return y
end
_chebtech_check_metadata(x, ::Type, name) = throw(ArgumentError("$name must be real"))

_chebtech_metadata(c::AbstractVector{T}, x, name) where {T} =
    _chebtech_check_metadata(x, real(T), name)
function _chebtech_metadata(c::AbstractMatrix{T}, x, name) where {T}
    x isa AbstractVector || throw(ArgumentError("$name must be a vector for a component series"))
    length(x) == size(c, 2) || throw(DimensionMismatch("$name must have one entry per component"))
    return real(T)[_chebtech_check_metadata(v, real(T), name) for v in x]
end

function _chebtech_sample_scale(v::AbstractVector{T}) where {T}
    scale = zero(real(T))
    @inbounds for value in v
        magnitude = abs(value)
        isnan(magnitude) || (scale = max(scale, magnitude))
    end
    return scale
end
_chebtech_sample_scale(v::AbstractMatrix{T}) where {T} =
    real(T)[_chebtech_sample_scale(col) for col in eachcol(v)]

_chebtech_owned(F, c, happy, scale, tol) =
    F(_ChebyshevOwned(), c, happy, scale, tol, real(eltype(c)))

function _chebtech_series_from_data(F, c, samples, happy, scale, tol, threading)
    normal_scale = if scale === nothing
        _chebtech_sample_scale(samples === nothing ? _chebtech_series_transform(F, c, Val(false), threading) : samples)
    else
        _chebtech_metadata(c, scale, :vscale)
    end
    normal_tol = tol === nothing ? nothing : _chebtech_metadata(c, tol, :epslevel)
    return _chebtech_owned(F, c, happy, normal_scale, normal_tol)
end

"""
    from_coefficients(Chebyshev1 | Chebyshev2, coeffs; ishappy=!isempty(coeffs),
                      vscale=nothing, epslevel=nothing, execution=ExecutionOptions())

Copy Chebyshev coefficients into a native series. Supply a vector for a
scalar series or a matrix for flat components. The default vertical scale
is computed from samples at the family's nodes.
"""
function from_coefficients(F::Type{<:_ChebyshevSeries}, c::AbstractVecOrMat{T};
                           ishappy::Bool=!isempty(c), vscale=nothing, epslevel=nothing,
                           execution::ExecutionOptions=ExecutionOptions()) where {T<:_R2RNumber}
    _chebtech_check_shape(c)
    threading = _execution_threading(execution)
    return _chebtech_series_from_data(F, Array(c), nothing, ishappy, vscale, epslevel, threading)
end

"""
    from_values(Chebyshev1 | Chebyshev2, values; ishappy=!isempty(values), vscale=nothing,
                epslevel=nothing, execution=ExecutionOptions())

Construct a Chebyshev expansion from samples in increasing node order.
Preserve the input precision and vector or matrix output kind.
"""
function from_values(F::Type{<:_ChebyshevSeries}, values::AbstractVecOrMat{T};
                     ishappy::Bool=!isempty(values), vscale=nothing, epslevel=nothing,
                     execution::ExecutionOptions=ExecutionOptions()) where {T<:_R2RNumber}
    _chebtech_check_shape(values)
    threading = _execution_threading(execution)
    c = _chebtech_series_transform(F, values, Val(true), threading)
    return _chebtech_series_from_data(F, c, values, ishappy, vscale, epslevel, threading)
end

"""Return samples at the series' Chebyshev nodes in a new array."""
samplevalues(f::_ChebyshevSeries; execution::ExecutionOptions=ExecutionOptions()) =
    _chebtech_series_transform(_chebtech_family(f), f.coeffs, Val(false), _execution_threading(execution))

"""
    resize_series(f, n; execution=ExecutionOptions())

Pad the expansion with zero coefficients or truncate it to `n` rows.
Truncation recomputes the sample scale and clears the effective tolerance.
"""
function resize_series(f::_ChebyshevSeries, n::Integer; execution::ExecutionOptions=ExecutionOptions())
    n >= 0 || throw(ArgumentError("coefficient count must be nonnegative"))
    n == length(f) && return f
    F = _chebtech_family(f)
    c = zeros(eltype(f), n, Base.tail(size(f.coeffs))...)
    rows = min(n, length(f))
    for (dest, src) in zip(eachcol(c), eachcol(f.coeffs))
        copyto!(dest, 1, src, 1, rows)
    end
    if n > length(f)
        return _chebtech_owned(F, c, f.ishappy, copy(f.vscale), f.epslevel === nothing ? nothing : copy(f.epslevel))
    end
    return _chebtech_series_from_data(F, c, nothing, f.ishappy, nothing, nothing, _execution_threading(execution))
end

function Chebyshev2(f::ChebTech2)
    c = f.coeffs
    m = size(c, 2)
    # Legacy prolongation can give an empty series a nonzero row count.
    m == 0 && return _chebtech_owned(Chebyshev2, copy(c), f.ishappy, Float64[], nothing)
    return from_coefficients(Chebyshev2, m == 1 ? vec(c) : c; ishappy=f.ishappy)
end

function ChebTech2(f::Chebyshev2)
    c = _tomat(f.coeffs)
    # Convert and narrow directly into the new object's owned storage.
    a = if eltype(c) <: Real
        Matrix{Float64}(c)
    elseif all(isreal, c)
        map(x -> Float64(real(x)), c)
    else
        Matrix{ComplexF64}(c)
    end
    dest = ChebTech2()
    setfield!(dest, :coeffs, a)
    setfield!(dest, :ishappy, f.ishappy)
    return dest
end

_chebtech_series_tech(::Type{Chebyshev1}) = ChebTech1
_chebtech_series_tech(::Type{Chebyshev2}) = ChebTech2
_chebtech_native_family(::Type{ChebTech1}) = Chebyshev1
_chebtech_native_family(::Type{ChebTech2}) = Chebyshev2

function _chebtech_series_transform(F::Type{S}, u::AbstractVector{T}, dir, threading) where {S,T}
    return vec(_chebtech_series_transform(F, _tomat(u), dir, threading))::Vector{T}
end
function _chebtech_series_transform(F::Type{S}, u::AbstractMatrix{T}, dir, threading) where {S,T}
    (isempty(u) || size(u, 1) == 1) && return Matrix{T}(u)
    tech = _chebtech_series_tech(F)
    v = _tomat(u)
    # In the established second-kind double-precision route, retaining the
    # port's real narrowing before FFT is important to MATLAB rounding.
    out = _chebtech_data_transform(tech, v, dir, threading)
    dest = (out isa Matrix{T} ? out : Matrix{T}(out))::Matrix{T}
    # Single precision FFTs can leave roundoff modes in a constant column,
    # especially at prime lengths. Keep exactly constant data exact.
    real(T) === Float32 && _chebtech_preserve_constants!(dest, v, dir)
    return dest
end

_chebtech_fit_transform(F::Type{S}, ::Bool, values::Vector, dir, threading) where {S} =
    _chebtech_series_transform(F, values, dir, threading)

function _chebtech_fit_transform(F::Type{S}, legacy::Bool, values::C, dir, threading) where {S,C<:Matrix}
    if legacy
        out = _chebtech_legacy_fit_transform(_chebtech_series_tech(F), values, dir, threading)
        return out isa C ? out : C(out)
    end
    return _chebtech_series_transform(F, values, dir, threading)::C
end

function _chebtech_legacy_fit_transform(T::Type{S}, values::AbstractMatrix, dir, threading) where {S}
    size(values, 1) <= 1 && return values
    if T === ChebTech2
        # Keep one batched transform, with FFTW selecting threads by size.
        return _chebtech_transform(T, _chebtech2_fft_input(values), dir, threading;
                                   r2r_chunking=false)
    end
    return _chebtech_data_transform(T, values, dir, threading)
end

function _chebtech_preserve_constants!(dest, input, ::Val{true})
    for (c, v) in zip(eachcol(dest), eachcol(input))
        value = first(v)
        if isfinite(value) && all(==(value), v)
            fill!(c, zero(eltype(c)))
            c[1] = value
        end
    end
    return dest
end

function _chebtech_preserve_constants!(dest, input, ::Val{false})
    for (v, c) in zip(eachcol(dest), eachcol(input))
        if isfinite(c[1]) && all(iszero, view(c, 2:length(c)))
            fill!(v, c[1])
        end
    end
    return dest
end

_chebtech_data_transform(::Type{ChebTech1}, u, dir, threading) =
    _chebtech_transform(ChebTech1, u, dir, threading)
_chebtech_data_transform(::Type{ChebTech2}, u, dir, threading) =
    _chebtech_transform(ChebTech2, _chebtech2_fft_input(u), dir, threading)

function _chebtech_data_transform(::Type{ChebTech2}, u::AbstractMatrix{T},
                                  ::Val{true}, threading) where {T<:Union{Float32,ComplexF32}}
    out = _chebtech2_r2r(u, Val(true), threading)
    out === nothing || return out
    return _chebtech_transform(ChebTech2, _chebtech_single_input(u), Val(true), threading)
end
function _chebtech_data_transform(::Type{ChebTech2}, u::AbstractMatrix{T},
                                  ::Val{false}, threading) where {T<:Union{Float32,ComplexF32}}
    out = _chebtech2_r2r(u, Val(false), threading)
    out === nothing || return out
    return _chebtech_transform(ChebTech2, _chebtech_single_input(u), Val(false), threading)
end

chop_index(f::_ChebyshevSeries, tol::Real=eps(real(eltype(f))); workspace=nothing) =
    chop_index(f.coeffs, tol; workspace)


_chebtech_single_input(u::Matrix) = narrowreal(u)
_chebtech_single_input(u::AbstractMatrix) = narrowreal(Matrix(u))
