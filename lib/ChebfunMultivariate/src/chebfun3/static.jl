# Static methods of @chebfun3 (outerProd, txm, unfold, fold, vals2coeffs,
# coeffs2vals, myind2sub, discreteHOSVD) and small MATLAB array helpers used
# throughout the chebfun3 component.

# ----------------------------------------------------- MATLAB array helpers --
# MATLAB `ndims`: trailing singleton dimensions (beyond the 2nd) do not count.
function _c3ndims(A)
    sz = size(A)
    nd = length(sz)
    while nd > 2 && sz[nd] == 1
        nd -= 1
    end
    return max(nd, 2)
end
_c3ndims(::Number) = 2

# MATLAB `size(A)` as a vector of length `max(nd, _c3ndims(A))` (padded with 1).
function _c3size(A, nd::Integer = 0)
    sz = A isa Number ? [1, 1] : collect(Int, size(A))
    n = max(nd, _c3ndims(A))
    while length(sz) < n
        push!(sz, 1)
    end
    return sz[1:max(n, _c3ndims(A))]
end

# MATLAB `if ( size(A) ~= size(B) )`: true iff all dimensions differ.
function _c3sizediff(A, B)
    sa = _c3size(A); sb = _c3size(B)
    length(sa) == length(sb) || return true
    return all(sa .!= sb)
end

# MATLAB `permute(A, perm)` where `perm` may be longer than ndims(A).
function _c3permute(A, perm)
    perm = collect(Int, perm)
    sz = _c3size(A, length(perm))
    B = reshape(A isa Number ? fill(A, 1, 1) : A, sz[1:length(perm)]...)
    return permutedims(B, perm)
end
# MATLAB `ipermute(A, perm)`.
_c3ipermute(A, perm) = _c3permute(A, invperm(collect(Int, perm)))

"""
    _c3squeeze(A)

MATLAB `squeeze`: remove singleton dimensions, except that 2D arrays (in the
MATLAB sense, i.e. ignoring trailing singletons) are returned unchanged as
matrices and a result with one non-singleton dimension is a column (n x 1).
"""
function _c3squeeze(A)
    A isa Number && return fill(A, 1, 1)
    nd = _c3ndims(A)
    sz = size(A)
    if nd <= 2
        return reshape(A, sz[1], length(sz) >= 2 ? sz[2] : 1)
    end
    s = [d for d in sz if d != 1]
    if isempty(s)
        return reshape(A, 1, 1)
    elseif length(s) == 1
        return reshape(A, s[1], 1)
    end
    return reshape(A, s...)
end

# MATLAB `[xx, yy, zz] = ndgrid(x, y, z)`.
function _c3ndgrid(x, y, z)
    x = vec(collect(x)); y = vec(collect(y)); z = vec(collect(z))
    xx = [x[i] for i in eachindex(x), j in eachindex(y), k in eachindex(z)]
    yy = [y[j] for i in eachindex(x), j in eachindex(y), k in eachindex(z)]
    zz = [z[k] for i in eachindex(x), j in eachindex(y), k in eachindex(z)]
    return xx, yy, zz
end
# MATLAB `[xx, yy] = ndgrid(x, y)`.
function _c3ndgrid(x, y)
    x = vec(collect(x)); y = vec(collect(y))
    return [x[i] for i in eachindex(x), j in eachindex(y)],
           [y[j] for i in eachindex(x), j in eachindex(y)]
end
# MATLAB `[xx, yy, zz] = meshgrid(x, y, z)` (y varies along dim 1, x along dim 2).
function _c3meshgrid(x, y, z)
    x = vec(collect(x)); y = vec(collect(y)); z = vec(collect(z))
    xx = [x[j] for i in eachindex(y), j in eachindex(x), k in eachindex(z)]
    yy = [y[i] for i in eachindex(y), j in eachindex(x), k in eachindex(z)]
    zz = [z[k] for i in eachindex(y), j in eachindex(x), k in eachindex(z)]
    return xx, yy, zz
end
_c3meshgrid(x) = _c3meshgrid(x, x, x)

# Linear index -> (i, j, k) (MATLAB `ind2sub(size(A), ind)` for 3D arrays).
function _c3ind2sub3(sz, ind::Integer)
    s = (sz..., 1, 1, 1)
    ci = CartesianIndices((s[1], s[2], s[3]))[ind]
    return ci[1], ci[2], ci[3]
end

# ------------------------------------------------------------ outerProd -----
"""
    T = chebfun3_outerProd(A, B)

Port of `chebfun3.outerProd`: outer product of the discrete tensors `A` and
`B`, `T(i1,...,j1,...) = A(i1,...) * B(j1,...)`.
"""
function chebfun3_outerProd(A, B)
    sizeA = _c3size(A)
    sizeB = _c3size(B)
    vecA = A isa Number ? [A] : vec(A)
    vecB = B isa Number ? [B] : vec(B)
    T_mat = vecA * transpose(vecB)
    size_T = [sizeA; sizeB]
    return fold(ChebFun3, T_mat, size_T, 1:2, 3:length(size_T))
end

# ------------------------------------------------------------------ txm -----
"""
    T = txm(ChebFun3, T, A, k)

Port of `chebfun3.txm`: tensor-times-matrix product along mode `k`,
`T x_k A` (the mode-`k` fibers of `T` are multiplied by `A`).
"""
function txm(::Type{ChebFun3}, T, A, contractionMode::Integer)
    T isa Number && (T = fill(T, 1, 1))
    A isa Number && (A = fill(A, 1, 1))
    A isa AbstractVector && (A = reshape(A, :, 1))
    dim = max(_c3ndims(T), contractionMode)
    size_T = _c3size(T, dim)
    unContractedModes = [collect(1:contractionMode-1); collect(contractionMode+1:dim)]
    if contractionMode == 1
        T_mat = unfold(ChebFun3, T, [contractionMode], unContractedModes)
    else
        T_mat = unfold(ChebFun3, T, unContractedModes, [contractionMode])
    end
    if size(A, 2) != size_T[contractionMode]
        cheb_error("CHEBFUN:CHEBFUN3:txm", "Tensor-matrix dimensions do not agree")
    end
    if contractionMode == 1
        T_mat = A * T_mat
    else
        T_mat = T_mat * transpose(A)
    end
    if contractionMode == 1
        size_T[contractionMode] = size(T_mat, 1)
    else
        size_T[contractionMode] = size(T_mat, 2)
    end
    if contractionMode == 1
        return fold(ChebFun3, T_mat, size_T, [contractionMode], unContractedModes)
    else
        return fold(ChebFun3, T_mat, size_T, unContractedModes, [contractionMode])
    end
end

# ------------------------------------------------------------ unfold/fold ---
"""
    A = unfold(ChebFun3, T, rowDims[, colDims])

Port of `chebfun3.unfold`: matricization of the tensor `T`; the modes
`rowDims` index the rows of `A`, the modes `colDims` (default: all other
modes) its columns.
"""
function unfold(::Type{ChebFun3}, T, rowDims, colDims = nothing)
    T isa Number && (T = fill(T, 1, 1))
    nd = _c3ndims(T)
    rowDims = collect(Int, vec([rowDims;]))
    if colDims !== nothing
        colDims = collect(Int, vec([colDims;]))
        rowDims = rowDims[rowDims .<= nd]
        colDims = colDims[colDims .<= nd]
    else
        colDims = setdiff(1:nd, rowDims)
    end
    perm = [rowDims; colDims]
    sizeT = _c3size(T, max(3, maximum(perm; init = 0)))
    Tp = _c3permute(T, perm)
    return reshape(Tp, prod(sizeT[rowDims]; init = 1), prod(sizeT[colDims]; init = 1))
end

"""
    T = fold(ChebFun3, A, sizeT, rowDims, colDims)

Port of `chebfun3.fold`: inverse of `unfold`; reshape the matrix `A` into a
tensor of size `sizeT`.
"""
function fold(::Type{ChebFun3}, A, sizeT, rowDims, colDims)
    sizeT = collect(Int, vec([sizeT;]))
    while length(sizeT) < 2
        push!(sizeT, 1)
    end
    dim = length(sizeT)
    rowDims = collect(Int, vec([rowDims;]))
    colDims = collect(Int, vec([colDims;]))
    rowDims = rowDims[rowDims .<= dim]
    colDims = colDims[colDims .<= dim]
    perm = [rowDims; colDims]
    A isa Number && (A = fill(A, 1, 1))
    T = reshape(A, sizeT[perm]...)
    return permutedims(T, invperm(perm))
end

# --------------------------------------------------- vals2coeffs/coeffs2vals --
"""
    C = vals2coeffs(ChebFun3, V)

Port of `chebfun3.vals2coeffs`: 3D tensor of values at tensor Chebyshev
points (2nd kind) -> 3D tensor of Chebyshev coefficients.
"""
function vals2coeffs(::Type{ChebFun3}, F)
    F = _c3as3(F)
    m, n, p = size(F)
    F1 = unfold(ChebFun3, F, 1)
    F1 = vals2coeffs(ChebTech2, F1)
    F1 = fold(ChebFun3, F1, [m, n, p], 1, [2, 3])
    F2 = unfold(ChebFun3, F1, 2)
    F2 = vals2coeffs(ChebTech2, F2)
    F2 = fold(ChebFun3, F2, [m, n, p], 2, [1, 3])
    F3 = unfold(ChebFun3, F2, 3)
    F3 = vals2coeffs(ChebTech2, F3)
    return fold(ChebFun3, F3, [m, n, p], 3, [1, 2])
end

"""
    V = coeffs2vals(ChebFun3, C)

Port of `chebfun3.coeffs2vals`: inverse of `vals2coeffs(ChebFun3, ...)`.
"""
function coeffs2vals(::Type{ChebFun3}, C)
    C = _c3as3(C)
    m, n, p = size(C)
    C1 = unfold(ChebFun3, C, 1)
    C1 = coeffs2vals(ChebTech2, C1)
    C1 = fold(ChebFun3, C1, [m, n, p], 1, [2, 3])
    C2 = unfold(ChebFun3, C1, 2)
    C2 = coeffs2vals(ChebTech2, C2)
    C2 = fold(ChebFun3, C2, [m, n, p], 2, [1, 3])
    C3 = unfold(ChebFun3, C2, 3)
    C3 = coeffs2vals(ChebTech2, C3)
    return fold(ChebFun3, C3, [m, n, p], 3, [1, 2])
end

# A numeric array as a 3D array (no type conversion).
_c3as3(x::Number) = fill(x, 1, 1, 1)
_c3as3(x::AbstractVector) = reshape(x, :, 1, 1)
_c3as3(x::AbstractMatrix) = reshape(x, size(x, 1), size(x, 2), 1)
_c3as3(x::AbstractArray{<:Any,3}) = x
_c3as3(x::AbstractArray) = reshape(x, size(x, 1), size(x, 2), size(x, 3))

# ------------------------------------------------------------- myind2sub ----
"""
    row, col = chebfun3_myind2sub(siz, ndx)

Port of `chebfun3.myind2sub`: faster `ind2sub` for matrices.
"""
function chebfun3_myind2sub(siz, ndx::Integer)
    vi = rem(ndx - 1, siz[1]) + 1
    col = div(ndx - vi, siz[1]) + 1
    row = (vi - 1) + 1
    return row, col
end

# --------------------------------------------------------- discreteHOSVD ----
"""
    core, U1, U2, U3 = chebfun3_discreteHOSVD(T)

Port of `chebfun3.discreteHOSVD`: higher-order SVD of a discrete tensor.
"""
function chebfun3_discreteHOSVD(T)
    T1 = unfold(ChebFun3, T, 1)
    U1 = svd(T1).U
    T2 = unfold(ChebFun3, T, 2)
    U2 = svd(T2).U
    T3 = unfold(ChebFun3, T, 3)
    U3 = svd(T3).U
    core = txm(ChebFun3, txm(ChebFun3, txm(ChebFun3, T, U1', 1), U2', 2), U3', 3)
    return core, U1, U2, U3
end
