const _TRIGTECH_BLOCK = 128

"""
    FourierWorkspace(R)

Reusable scratch for batched Fourier evaluation with promoted real
precision `R`. Use a separate workspace for each simultaneous call.
"""
struct FourierWorkspace{R}
    phase_real::Vector{R}
    phase_imag::Vector{R}
    positive_real::Vector{R}
    positive_imag::Vector{R}
    negative_real::Vector{R}
    negative_imag::Vector{R}

    function FourierWorkspace(::Type{R}) where {R<:_ChebReal}
        return new{R}(ntuple(_ -> Vector{R}(undef, _TRIGTECH_BLOCK), 6)...)
    end
end

_trigtech_work_arrays(w::FourierWorkspace) =
    (w.phase_real, w.phase_imag, w.positive_real, w.positive_imag, w.negative_real, w.negative_imag)

function _trigtech_eval_workspace(workspace, ::Type{T}, arrays...) where {T}
    workspace === nothing && return
    workspace isa FourierWorkspace{real(T)} ||
        throw(ArgumentError("expected FourierWorkspace{$(real(T))}"))
    any(a -> any(w -> Base.mightalias(a, w), _trigtech_work_arrays(workspace)), arrays) &&
        throw(ArgumentError("workspace aliases an input or destination"))
    return
end

@inline function _trigtech_nyquist(k, x::R) where {R<:_ChebReal}
    # Retain the low part of k*x before evaluating the reduced phase.
    phase = R(k) * x
    isfinite(phase) || return cospi(phase)
    correction = fma(R(k), x, -phase)
    iszero(correction) && return cospi(phase)
    s, c = sincospi(phase)
    ds, dc = sincospi(correction)
    return c * dc - s * ds
end
_trigtech_nyquist(k, x) = cospi(k * x)

# Positive and negative frequencies use separate Horner recurrences so
# complex arguments do not require a growing power times a decaying one.
@inline function _trigtech_at(x::X, c) where {X}
    n = length(c)
    Z = Complex{real(X)}
    n == 0 && return zero(Z)
    mid = _trigtech_mid(n)
    @inbounds n == 1 && return Z(c[1])
    even = iseven(n)
    z = cispi(x)
    zbar = X <: Real ? conj(z) : cispi(-x)
    pos = neg = zero(Z)
    @inbounds for j in n-mid:-1:1
        pos = Z(c[mid+j]) + z * pos
        neg = Z(c[mid-j]) + zbar * neg
    end
    @inbounds y = Z(c[mid]) + (z * pos + zbar * neg)
    @inbounds if even && !iszero(c[1])
        y += _trigtech_nyquist(mid-1, x) * Z(c[1])
    end
    return y
end

# The two centered recurrences avoid multiplying a low mode by a long
# power and then canceling the phase. Separate real and imaginary buffers
# let the point updates vectorize with contiguous accesses.
function _trigtech_eval_block!(dest, x, c, kind, j, pts, work::FourierWorkspace{R}) where {R}
    zre, zim, pre, pim, nre, nim = _trigtech_work_arrays(work)
    n = length(c)
    mid = _trigtech_mid(n)
    T = eltype(dest)
    project = _trigtech_realcol(kind, j)
    nyquist = iseven(n) && !iszero(c[1])
    center = Complex{R}(c[mid])
    @inbounds for start in first(pts):_TRIGTECH_BLOCK:last(pts)
        count = min(_TRIGTECH_BLOCK, last(pts)-start+1)
        for i in 1:count
            zim[i], zre[i] = sincospi(R(x[start+i-1]))
            pre[i] = pim[i] = nre[i] = nim[i] = zero(R)
        end
        for k in n-mid:-1:1
            p, q = Complex{R}(c[mid+k]), Complex{R}(c[mid-k])
            @simd for i in 1:count
                u, v = zre[i], zim[i]
                p1, p2 = pre[i], pim[i]
                q1, q2 = nre[i], nim[i]
                pre[i] = real(p) + (u * p1 - v * p2)
                pim[i] = imag(p) + (u * p2 + v * p1)
                nre[i] = real(q) + (u * q1 + v * q2)
                nim[i] = imag(q) + (u * q2 - v * q1)
            end
        end
        for i in 1:count
            phase = complex(zre[i], zim[i])
            z = center + (phase * complex(pre[i], pim[i]) + conj(phase) * complex(nre[i], nim[i]))
            if nyquist
                z += c[1] * _trigtech_nyquist(mid-1, R(x[start+i-1]))
            end
            dest[start+i-1] = project ? T(real(z)) : T(z)
        end
    end
    return dest
end

function _trigtech_eval_chunk!(dest, x, f, pts, workspace, ::Type{P}) where {P}
    V = eltype(dest)
    blocked = P <: _ChebReal && length(f) >= 16 && length(pts) >= 32
    work = blocked && workspace === nothing ? FourierWorkspace(real(V)) : workspace
    for j in 1:ncomponents(f)
        col = view(dest, :, j)
        coeff = view(f.coeffs, :, j)
        if blocked
            _trigtech_eval_block!(col, x, coeff, f.kind, j, pts, work)
        else
            @inbounds for i in pts
                col[i] = _trigtech_project(_trigtech_at(P(x[i]), coeff), f.kind, j, V, P)
            end
        end
    end
    return dest
end

function _trigtech_is_grid(x, n, ::Type{R}) where {R}
    length(x) == n || return false
    # Match the native nodes in their own precision, including the endpoint.
    step = inv(R(n))
    x[1] == -one(R) || return false
    @inbounds for i in 2:n
        x[i] == (-n + 2(i-1)) * step || return false
    end
    return true
end

@inline function _trigtech_node_index(x::R, n, step::R) where {R}
    -one(R) <= x < one(R) || return 0
    x == -one(R) && return 1
    i = round(Int, (x + one(R)) * (R(n) / 2))
    # The rounded index only identifies a candidate. Check the exact grid
    # formula so nearby off-grid points keep their own phases.
    return 0 < i < n && x == (-n + 2i) * step ? i + 1 : 0
end

function _trigtech_scalar_node(x::P, f::FourierSeries{R}) where {P,R}
    n = length(f)
    return P === R && n > 1 ? _trigtech_node_index(x, n, inv(R(n))) : 0
end

function _trigtech_evaluate!(dest, x, f::FourierSeries{R}, workspace, ::Type{P}, policy) where {R,P}
    isempty(dest) && return dest
    n = length(f)
    if P === R && n > 1
        if _trigtech_is_grid(x, n, R)
            return copyto!(dest, _trigtech_samplevalues(f.coeffs, f.kind, policy))
        end
        step = inv(R(n))
        hit = findfirst(t -> _trigtech_node_index(R(t), n, step) > 0, x)
        if hit !== nothing
            samples = _trigtech_samplevalues(f.coeffs, f.kind, policy)
            off_grid = collect(1:hit-1)
            @inbounds for i in hit:length(x)
                node = _trigtech_node_index(R(x[i]), n, step)
                if iszero(node)
                    push!(off_grid, i)
                else
                    for j in axes(dest, 2)
                        dest[i, j] = samples[node, j]
                    end
                end
            end
            if !isempty(off_grid)
                rows = dest isa AbstractVector ? view(dest, off_grid) : view(dest, off_grid, :)
                _trigtech_evaluate_points!(rows, view(x, off_grid), f, workspace, P, policy.workers)
            end
            return dest
        end
    end
    return _trigtech_evaluate_points!(dest, x, f, workspace, P, policy.workers)
end

function _trigtech_evaluate_points!(dest, x, f, workspace, ::Type{P}, budget) where {P}
    n = length(x)
    updates = length(dest) * length(f)
    chunks = real(P) === BigFloat || updates < 2097152 ? 1 :
        min(budget, n ÷ 4096, updates ÷ 524288)
    chunks <= 1 && return _trigtech_eval_chunk!(dest, x, f, 1:n, workspace, P)
    @sync for j in 1:chunks
        pts = (fld((j-1)*n, chunks)+1):fld(j*n, chunks)
        work = j == 1 ? workspace : nothing
        Threads.@spawn _trigtech_eval_chunk!(dest, x, f, pts, work, P)
    end
    return dest
end

_trigtech_point_type(::Type{X}, ::Type{R}, ::Type{V}) where {X,R,V} =
    promote_type(_chebtech_coordinate_type(X, R), real(V))

function _trigtech_scalar_value(f, x::P, ::Type{V}, policy) where {P,V}
    node = _trigtech_scalar_node(x, f)
    node > 1 && return _trigtech_samplevalues(f.coeffs, f.kind, policy)[node]::V
    return _trigtech_project(_trigtech_at(x, f.coeffs), f.kind, 1, V, P)
end

function (f::FourierSeries{R,C})(x::X) where {R<:_ChebReal,C<:Vector{Complex{R}},X<:_ChebCoordinate}
    V = _chebtech_eval_type(eltype(f), X)
    P = _trigtech_point_type(X, R, V)
    return _trigtech_scalar_value(f, P(x), V, _trigtech_execution())
end

function (f::FourierSeries{R,C})(x::X) where {R<:_ChebReal,C<:Matrix{Complex{R}},X<:_ChebCoordinate}
    return evaluate!(Vector{_chebtech_eval_type(eltype(f), X)}(undef, ncomponents(f)), f, x)
end

function (f::FourierSeries{R,C})(x::AbstractVector{X}) where {R,C,X<:_ChebCoordinate}
    dims = C <: Vector ? (length(x),) : (length(x), ncomponents(f))
    return evaluate!(Array{_chebtech_eval_type(eltype(f), X)}(undef, dims), f, x)
end

"""
    evaluate!(dest, f::FourierSeries, x; workspace=nothing, execution=ExecutionOptions())

Evaluate a Fourier series into a caller-owned destination. For a vector
of coordinates the destination is a vector or a points-by-components
matrix. For a scalar coordinate use a `Ref`, a zero-dimensional array,
or a component vector. Destination elements use the promoted precision.
"""
function evaluate!(dest::AbstractArray, f::FourierSeries{R,C}, x::AbstractVector{X};
                   workspace=nothing, execution::ExecutionOptions=ExecutionOptions()) where {R,C,X<:_ChebCoordinate}
    V = _chebtech_eval_type(eltype(f), X)
    dims = C <: Vector ? (length(x),) : (length(x), ncomponents(f))
    _chebtech_eval_destination(dest, V, dims, f.coeffs, x)
    _trigtech_eval_workspace(workspace, V, dest, f.coeffs, x)
    P = _trigtech_point_type(X, R, V)
    return _trigtech_evaluate!(dest, x, f, workspace, P, _trigtech_execution(execution))
end

function evaluate!(dest::AbstractVector, f::FourierSeries{R,C}, x::X;
                   workspace=nothing, execution::ExecutionOptions=ExecutionOptions()) where {R<:_ChebReal,C<:Matrix{Complex{R}},X<:_ChebCoordinate}
    V = _chebtech_eval_type(eltype(f), X)
    P = _trigtech_point_type(X, R, V)
    _chebtech_eval_destination(dest, V, (ncomponents(f),), f.coeffs)
    _trigtech_eval_workspace(workspace, V, dest, f.coeffs)
    node = _trigtech_scalar_node(P(x), f)
    if !isempty(dest) && node > 1
        samples = _trigtech_samplevalues(f.coeffs, f.kind, _trigtech_execution(execution))
        return copyto!(dest, view(samples, node, :))
    end
    @inbounds for j in eachindex(dest)
        dest[j] = _trigtech_project(_trigtech_at(P(x), view(f.coeffs, :, j)), f.kind, j, V, P)
    end
    return dest
end

function evaluate!(dest::Union{Ref,AbstractArray{<:Any,0}}, f::FourierSeries{R,C}, x::X;
                   workspace=nothing, execution::ExecutionOptions=ExecutionOptions()) where {R<:_ChebReal,C<:Vector{Complex{R}},X<:_ChebCoordinate}
    V = _chebtech_eval_type(eltype(f), X)
    eltype(dest) === V || throw(ArgumentError("expected destination element type $V"))
    storage = dest isa Base.RefArray ? dest.x : dest
    Base.mightalias(storage, f.coeffs) && throw(ArgumentError("destination aliases coefficients"))
    _trigtech_eval_workspace(workspace, V, storage, f.coeffs)
    P = _trigtech_point_type(X, R, V)
    dest[] = _trigtech_scalar_value(f, P(x), V, _trigtech_execution(execution))
    return dest
end

evaluate!(dest, f::FourierSeries, x::_ChebCoordinate; kwargs...) =
    throw(DimensionMismatch("destination shape does not match scalar-point output"))
