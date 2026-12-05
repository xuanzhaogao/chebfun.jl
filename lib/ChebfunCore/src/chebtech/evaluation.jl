const _CHEBTECH_BLOCK = 128

"""
    ClenshawWorkspace(T)

Reusable scratch for `evaluate!` with promoted value type `T`. Use a
separate workspace for each simultaneous evaluation.
"""
struct ClenshawWorkspace{T}
    first::Vector{T}
    second::Vector{T}

    ClenshawWorkspace(::Type{T}) where {T} =
        new{T}(Vector{T}(undef, _CHEBTECH_BLOCK), Vector{T}(undef, _CHEBTECH_BLOCK))
end

_chebtech_coordinate_type(::Type{X}, ::Type{R}) where {X,R} = X
_chebtech_coordinate_type(::Type{<:Integer}, ::Type{R}) where {R} = R
_chebtech_coordinate_type(::Type{<:Complex{<:Integer}}, ::Type{R}) where {R} = Complex{R}
_chebtech_eval_type(::Type{T}, ::Type{X}) where {T,X} =
    promote_type(T, _chebtech_coordinate_type(X, real(T)))

# Pass X separately so real coordinates stay real when coefficients are complex.
@inline function _chebtech_clenshaw_at(x, c, ::Type{T}, ::Type{X}) where {T,X}
    xi = 2 * convert(X, x)
    bk1 = zero(T)
    bk2 = zero(T)
    n = length(c)
    @inbounds for k in n:-2:3
        bk2 = c[k] + xi * bk1 - bk2
        bk1 = c[k-1] + xi * bk2 - bk1
    end
    @inbounds if iseven(n)
        bk1, bk2 = c[2] + xi * bk1 - bk2, bk1
    end
    @inbounds return convert(T, c[1] + (one(real(T)) / 2) * xi * bk1 - bk2)
end

function _chebtech_clenshaw_block!(dest, x, c, points, work::ClenshawWorkspace{T},
                                   ::Type{X}) where {T,X}
    b1, b2 = work.first, work.second
    n = length(c)
    @inbounds for start in first(points):_CHEBTECH_BLOCK:last(points)
        count = min(_CHEBTECH_BLOCK, last(points) - start + 1)
        @simd for i in 1:count
            b1[i] = zero(T)
            b2[i] = zero(T)
        end
        for k in n:-1:2
            ck = c[k]
            @simd for i in 1:count
                xi = 2 * convert(X, x[start+i-1])
                b2[i] = ck + xi * b1[i] - b2[i]
            end
            b1, b2 = b2, b1
        end
        @simd for i in 1:count
            xi = 2 * convert(X, x[start+i-1])
            dest[start+i-1] = c[1] + (one(real(T)) / 2) * xi * b1[i] - b2[i]
        end
    end
    return dest
end

function _chebtech_clenshaw_chunk!(dest, x, c, points, workspace, ::Type{X}) where {X}
    T = eltype(dest)
    n = size(c, 1)
    blocked = n >= 8 && length(points) >= 32 && T <: _R2RNumber
    work = blocked && workspace === nothing ? ClenshawWorkspace(T) : workspace
    for j in axes(c, 2)
        col, coeff = view(dest, :, j), view(c, :, j)
        if n == 0
            fill!(view(col, points), zero(T))
        elseif blocked
            _chebtech_clenshaw_block!(col, x, coeff, points, work, X)
        else
            @inbounds for i in points
                col[i] = _chebtech_clenshaw_at(x[i], coeff, T, X)
            end
        end
    end
    return dest
end

function _chebtech_clenshaw!(dest, x, c, workspace, ::Type{X}, budget) where {X}
    isempty(dest) && return dest
    nx = length(x)
    T = eltype(dest)
    chunks = real(T) === BigFloat ? 1 :
        min(budget, nx ÷ 4096, length(dest) * size(c, 1) ÷ 524288)
    if chunks <= 1
        return _chebtech_clenshaw_chunk!(dest, x, c, 1:nx, workspace, X)
    end
    @sync for j in 1:chunks
        points = (fld((j-1)*nx, chunks)+1):fld(j*nx, chunks)
        work = j == 1 ? workspace : nothing
        Threads.@spawn _chebtech_clenshaw_chunk!(dest, x, c, points, work, X)
    end
    return dest
end

function _chebtech_eval_destination(dest, ::Type{T}, dims, inputs...) where {T}
    size(dest) == dims || throw(DimensionMismatch("expected destination shape $dims"))
    eltype(dest) === T || throw(ArgumentError("expected destination element type $T"))
    Base.require_one_based_indexing(dest, inputs...)
    any(a -> Base.mightalias(dest, a), inputs) &&
        throw(ArgumentError("destination aliases an input"))
    return nothing
end

function _chebtech_eval_workspace(workspace, ::Type{T}, arrays...) where {T}
    workspace === nothing && return
    workspace isa ClenshawWorkspace{T} ||
        throw(ArgumentError("expected ClenshawWorkspace{$T}"))
    for a in arrays
        (Base.mightalias(a, workspace.first) || Base.mightalias(a, workspace.second)) &&
            throw(ArgumentError("workspace aliases an input or destination"))
    end
    return
end

"""
    evaluate!(dest, f, x; workspace=nothing, execution=ExecutionOptions())

Evaluate a native Chebyshev series. At a vector of points, write either a
vector or a points-by-components matrix. At a scalar point, write to a
zero-dimensional array (or `Ref`) for scalar output or a component vector.
The destination element type must match the promoted value type.
"""
function evaluate!(dest::AbstractArray, f::_ChebyshevSeries{T,C,R}, x::AbstractVector{X};
                   workspace=nothing, execution::ExecutionOptions=ExecutionOptions()) where {T,C,R,X<:_ChebCoordinate}
    V = _chebtech_eval_type(T, X)
    dims = C <: Vector ? (length(x),) : (length(x), ncomponents(f))
    _chebtech_eval_destination(dest, V, dims, f.coeffs, x)
    _chebtech_eval_workspace(workspace, V, dest, f.coeffs, x)
    P = promote_type(_chebtech_coordinate_type(X, R), real(V))
    _chebtech_clenshaw!(dest, x, f.coeffs, workspace, P, _execution_budget(execution))
    return dest
end

function (f::_ChebyshevSeries{T,C,R})(x::X) where {T,C<:Vector,R,X<:_ChebCoordinate}
    V = _chebtech_eval_type(T, X)
    P = promote_type(_chebtech_coordinate_type(X, R), real(V))
    return length(f) == 0 ? zero(V) : _chebtech_clenshaw_at(x, f.coeffs, V, P)
end

function (f::_ChebyshevSeries{T,C})(x::X) where {T,C<:Matrix,X<:_ChebCoordinate}
    return evaluate!(Vector{_chebtech_eval_type(T, X)}(undef, ncomponents(f)), f, x)
end

function (f::_ChebyshevSeries{T,C})(x::AbstractVector{X}) where {T,C,X<:_ChebCoordinate}
    dims = C <: Vector ? (length(x),) : (length(x), ncomponents(f))
    return evaluate!(Array{_chebtech_eval_type(T, X)}(undef, dims), f, x)
end

function evaluate!(dest::AbstractVector, f::_ChebyshevSeries{T,C,R}, x::X;
                   workspace=nothing, execution::ExecutionOptions=ExecutionOptions()) where {T,C<:Matrix,R,X<:_ChebCoordinate}
    V = _chebtech_eval_type(T, X)
    _chebtech_eval_destination(dest, V, (ncomponents(f),), f.coeffs)
    _chebtech_eval_workspace(workspace, V, dest, f.coeffs)
    P = promote_type(_chebtech_coordinate_type(X, R), real(V))
    @inbounds for j in eachindex(dest)
        dest[j] = length(f) == 0 ? zero(V) : _chebtech_clenshaw_at(x, view(f.coeffs, :, j), V, P)
    end
    return dest
end

function evaluate!(dest::Union{Ref,AbstractArray{<:Any,0}}, f::_ChebyshevSeries{T,C}, x::X;
                   workspace=nothing, execution::ExecutionOptions=ExecutionOptions()) where {T,C<:Vector,X<:_ChebCoordinate}
    V = _chebtech_eval_type(T, X)
    eltype(dest) === V || throw(ArgumentError("expected destination element type $V"))
    # Ref(A, i) can alias the coefficient or workspace arrays.
    storage = dest isa Base.RefArray ? dest.x : dest
    Base.mightalias(storage, f.coeffs) && throw(ArgumentError("destination aliases coefficients"))
    _chebtech_eval_workspace(workspace, V, storage, f.coeffs)
    dest[] = f(x)
    return dest
end

evaluate!(dest, f::_ChebyshevSeries, x::_ChebCoordinate; kwargs...) =
    throw(DimensionMismatch("destination shape does not match scalar-point output"))
