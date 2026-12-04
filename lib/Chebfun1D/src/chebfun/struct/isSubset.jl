# Top-level isSubset.m.

"""
    isSubset(A, B, tol)

Port of chebfun/isSubset.m: true if the domain `A` is a subset of the domain
`B` up to the tolerance `tol`, where `A` and `B` are domains of a chebfun,
chebfun2 or chebfun3 (vectors of length 2, 4 or 6 with `A[1] <= A[2]`,
`A[3] <= A[4]`, `A[5] <= A[6]`).  An empty `A` is a subset of any `B`.
"""
function isSubset(A, B, tol)
    if isempty(A)
        return true
    end
    if length(A) != length(B)
        cheb_error("CHEBFUN:isSubset:size", "Domains must have the same number of entries.")
    end
    if (A[1] < B[1] - tol) || (B[2] + tol < A[2])
        return false
    end
    # Recurse:
    return isSubset(A[3:end], B[3:end], tol)
end
