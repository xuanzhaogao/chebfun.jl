# Transposes of @chebfun objects: transpose, ctranspose (adjoint), permute.

"""
    transpose(F)

Port of @chebfun/transpose.m (MATLAB `F.'`): the non-conjugate transpose,
which converts a column CHEBFUN to a row CHEBFUN and vice versa.
"""
function Base.transpose(F::ChebFun)
    F = copy(F)
    F.isTransposed = !F.isTransposed
    return F
end
Base.transpose(F::Quasimatrix) = Quasimatrix(ChebFun[transpose(c) for c in F.columns])

"""
    F'  /  adjoint(F)  /  ctranspose(F)

Port of @chebfun/ctranspose.m: the complex conjugate transpose of `F`.
"""
Base.adjoint(F::ChebFun) = transpose(conj(F))
Base.adjoint(F::Quasimatrix) = Quasimatrix(ChebFun[adjoint(c) for c in F.columns])
ctranspose(F::AbstractChebfun) = adjoint(F)

"""
    permute(F, order)

Port of @chebfun/permute.m: rearrange the dimensions of `F`.  Since CHEBFUN
objects have two dimensions, `order` must be a permutation of `1:n` (n >= 2)
with `order[1:2]` equal to `[1, 2]` or `[2, 1]`; in the second case the
result is `transpose(F)`.
"""
function permute(f::AbstractChebfun, order)
    # MATLAB tries permute(eye(2), order) to catch any errors in the inputs:
    _permute_check(order)
    # If we got here, then order = [1, 2, ...] or [2, 1, ...].
    if order[1] == 2
        # Transpose f:
        f = transpose(f)
    end
    return f
end

# The checks of MATLAB's built-in PERMUTE(A, ORDER) for a 2D array A.
function _permute_check(order)
    v = vec(collect(order))
    n = length(v)
    if n < 2
        cheb_error("MATLAB:permute:tooFewIndices",
                   "ORDER must have at least N elements for an N-D array.")
    end
    if !all(x -> x isa Real && isinteger(x), v) || sort(Int.(v)) != collect(1:n)
        cheb_error("MATLAB:permute:badIndex",
                   "ORDER contains an invalid permutation index.")
    end
    return nothing
end
