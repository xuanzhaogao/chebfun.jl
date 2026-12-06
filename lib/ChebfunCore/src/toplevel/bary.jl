"""
    bary(x, fvals, xk=chebpts2(n), vk=barywts2(n))

Port of bary.m: barycentric interpolation of the values `fvals` (n x m) at
nodes `xk` with weights `vk`, evaluated at `x`. For one component the result
has the shape of `x`. For multiple components, the interpolated blocks are
concatenated horizontally and `x` must have at most two dimensions. For
constant data or when every sample column contains a NaN, array inputs with
two or more dimensions give a `length(x)` by `m` matrix.
"""
function bary(x, fvals::AbstractVecOrMat, xk = nothing, vk = nothing)
    F = fvals isa AbstractVector ? reshape(fvals, :, 1) : fvals
    n, m = size(F)
    scalarx = x isa Number
    sizex = scalarx ? () : size(x)
    if m > 1 && length(sizex) > 2
        cheb_error("CHEBFUN:bary:evalArrayAtNDArray",
                   "BARY does not support evaluation of vectors of polynomials at inputs with more than two dimensions.")
    end
    if xk === nothing
        xk = chebpts(ChebTech2, n)
    end
    if vk === nothing
        vk = barywts(ChebTech2, n)
    end
    xv = scalarx ? [x] : vec(x)
    if isempty(xv)
        return scalarx ? x : copy(x)
    end
    T = promote_type(eltype(F), eltype(xv), eltype(vk), Float64)
    # MATLAB returns early for constants and when every column has a NaN.
    if n == 1 || (m > 0 && all(col -> any(isnan, col), eachcol(F)))
        fx = n == 1 ? repeat(Matrix{T}(F), length(xv), 1) : fill(T(NaN), length(xv), m)
        if m == 1
            scalarx && return fx[1, 1]
            length(sizex) < 2 && return reshape(fx, sizex)
        end
        return fx
    end
    if length(xv) < 4 * length(xk)
        fx = zeros(T, length(xv), m)
        _chebtech_barycentric_blas!(fx, xv, F, xk, vk)
    else
        fx = Matrix{T}(undef, length(xv), m)
        _chebtech_legacy_barycentric!(fx, xv, F, xk, vk)
    end
    for k in findall(isnan, view(fx, :, 1))
        index = findfirst(==(xv[k]), vec(xk))
        if index !== nothing
            fx[k, :] = F[index, :]
        end
    end
    if m == 1
        scalarx && return fx[1, 1]
        return length(sizex) == 1 ? vec(fx) : reshape(fx, sizex)
    elseif m > 1 && length(sizex) == 2
        return reshape(fx, sizex[1], sizex[2] * m)
    end
    return fx
end

"""
    barycentric!(dest, x, values, nodes, weights; execution=ExecutionOptions())

Evaluate the second barycentric interpolation formula at the points in `x`.
The nodes, weights and value rows must have the same length. A vector of
values gives a vector result. A matrix gives a points-by-components result.
Copy the corresponding sample exactly at a node.
"""
function barycentric!(dest::AbstractVecOrMat, x::AbstractVector{X}, values::AbstractVecOrMat{V},
                      nodes::AbstractVector{N}, weights::AbstractVector{W};
                      execution::ExecutionOptions=ExecutionOptions()) where {X<:_ChebCoordinate,V<:_R2RNumber,N<:_ChebCoordinate,W<:_ChebCoordinate}
    n, m = size(values, 1), size(values, 2)
    n == length(nodes) == length(weights) ||
        throw(DimensionMismatch("one node and weight are required for each sample"))
    dims = values isa AbstractVector ? (length(x),) : (length(x), m)
    R = real(V)
    P = promote_type(R, _chebtech_coordinate_type(X, R),
                        _chebtech_coordinate_type(N, R), _chebtech_coordinate_type(W, R))
    _chebtech_eval_destination(dest, promote_type(V, P), dims, x, values, nodes, weights)
    return _chebtech_barycentric!(dest, x, values, nodes, weights, P, _execution_budget(execution))
end

function _chebtech_barycentric!(dest, x, v, nodes, weights, ::Type{P}, budget) where {P}
    nx, n, m = length(x), size(v, 1), size(v, 2)
    isempty(dest) && return dest
    if n == 1
        for j in 1:m
            fill!(view(dest, :, j), v[1, j])
        end
        return dest
    end
    chunks = real(eltype(dest)) === BigFloat ? 1 :
        min(budget, nx ÷ 4096, nx * n * m ÷ 524288)
    if chunks <= 1
        return _chebtech_barycentric_chunk!(dest, x, v, nodes, weights, 1:nx, P)
    end
    @sync for i in 1:chunks
        points = (fld((i-1)*nx, chunks)+1):fld(i*nx, chunks)
        Threads.@spawn _chebtech_barycentric_chunk!(dest, x, v, nodes, weights, points, P)
    end
    return dest
end

function _chebtech_barycentric_chunk!(dest, x, v, nodes, weights, points, ::Type{P}) where {P}
    if length(points) < 32 || real(eltype(dest)) === BigFloat
        return _chebtech_barycentric_scalar!(dest, x, v, nodes, weights, points, P)
    end
    block = min(128, length(points))
    denom = Vector{P}(undef, block)
    terms = similar(denom)
    hits = Vector{Int}(undef, block)
    @inbounds for start in first(points):block:last(points)
        count = min(block, last(points) - start + 1)
        fill!(denom, zero(P))
        fill!(hits, 0)
        for col in axes(v, 2)
            @simd for k in 1:count
                dest[start+k-1, col] = zero(eltype(dest))
            end
        end
        for j in eachindex(nodes, weights)
            node, weight = P(nodes[j]), P(weights[j])
            @simd for k in 1:count
                xi = P(x[start+k-1])
                hit = xi == node
                d = xi - node
                hits[k] = hit && hits[k] == 0 ? j : hits[k]
                term = weight / (hit ? one(P) : d)
                terms[k] = hit ? zero(P) : term
                denom[k] += terms[k]
            end
            for col in axes(v, 2)
                value = v[j, col]
                @simd for k in 1:count
                    i = start + k - 1
                    dest[i, col] += terms[k] * value
                end
            end
        end
        for col in axes(v, 2), k in 1:count
            i = start + k - 1
            dest[i, col] = hits[k] == 0 ? dest[i, col] / denom[k] : v[hits[k], col]
        end
    end
    return dest
end

function _chebtech_barycentric_scalar!(dest, x, v, nodes, weights, points, ::Type{P}) where {P}
    @inbounds for i in points
        xi = P(x[i])
        hit = findfirst(t -> xi == P(t), nodes)
        if hit !== nothing
            for col in axes(v, 2)
                dest[i, col] = v[hit, col]
            end
            continue
        end
        denom = zero(P)
        for col in axes(v, 2)
            dest[i, col] = zero(eltype(dest))
        end
        for j in eachindex(nodes, weights)
            weight = P(weights[j]) / (xi - P(nodes[j]))
            denom += weight
            for col in axes(v, 2)
                dest[i, col] += weight * v[j, col]
            end
        end
        for col in axes(v, 2)
            dest[i, col] /= denom
        end
    end
    return dest
end

# The legacy small-batch formula keeps its BLAS dot product and sum order.
function _chebtech_barycentric_blas!(dest, x, values, nodes, weights)
    for j in eachindex(x)
        xx = vec(weights ./ (x[j] .- nodes))
        denom = msum(xx)
        for k in axes(values, 2)
            dest[j, k] = (transpose(xx) * view(values, :, k)) / denom
        end
    end
    return dest
end

function _chebtech_legacy_barycentric!(dest, x, values, nodes, weights)
    # The old streaming expression formed each weight at the original input
    # precision, before adding it to the promoted denominator.
    P = promote_type(eltype(x), eltype(nodes), eltype(weights))
    if P === eltype(dest) === Float64 && promote_type(eltype(x), eltype(nodes)) === P &&
       length(nodes) == length(weights) == size(values, 1) &&
       !Base.has_offset_axes(x, values, nodes, weights) && all(isfinite, nodes)
        return _chebtech_barycentric!(dest, x, values, vec(nodes), vec(weights), P,
                                      _execution_budget(ExecutionOptions()))
    end
    num = zeros(eltype(dest), size(dest))
    denom = zeros(eltype(dest), length(x))
    for j in eachindex(nodes)
        tmp = weights[j] ./ (x .- nodes[j])
        num .+= tmp .* transpose(values[j, :])
        denom .+= tmp
    end
    dest .= num ./ denom
    return dest
end
