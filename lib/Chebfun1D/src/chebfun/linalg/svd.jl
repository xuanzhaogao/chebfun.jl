# Ports of @chebfun/svd.m, null.m, orth.m, pinv.m, rank.m, cond.m and
# subspace.m.

"""
    U, S, V = svd(A)            (or svd(A, 0))
    s = svd(A; nargout = 1)     (= svdvals(A))

Singular value decomposition of a CHEBFUN (port of @chebfun/svd.m).  For an
array-valued column CHEBFUN `A` with N columns, `S` is an N x N diagonal
Matrix with nonnegative diagonal elements in nonincreasing order, `U` a column
CHEBFUN with N orthonormal columns and `V` an N x N unitary matrix such that
`A = U*S*V'`.

If `A` is a row CHEBFUN with N rows, then `U` is a unitary matrix and `V'` is
an array-valued row CHEBFUN (`V` is a column CHEBFUN).

`svdvals(A)` (MATLAB `S = SVD(A)`) returns the vector of singular values.

The computation is carried out by orthogonalization operations following
Battles's 2005 thesis [1].

[1] Z. Battles, "Numerical Linear Algebra for Continuous Functions",
D. Phil. thesis, University of Oxford, 2005.

See also `qr`, `mrdivide`, `rank`.
"""
function svd(A::AbstractChebfun, econ = nothing; nargout::Int = 3)
    if econ !== nothing && !(econ isa AbstractArray && isempty(econ)) && econ != 0
        cheb_error("CHEBFUN:CHEBFUN:svd:twoArgs",
                   "Use svd(A) or svd(A, 0) for SVD of array-valued CHEBFUN.")
    end

    if _linalg_first(A).isTransposed     # A is a row CHEBFUN
        # Call CHEBFUN/QR():
        Q, R = qr(adjoint(A); nargout = 2)
        # Call discrete SVD():
        V, S, U = _linalg_svd(R)
        # Make V a CHEBFUN:
        V = mtimes(Q, V)
    else                                  # A is a column CHEBFUN
        # Call CHEBFUN/QR():
        Q, R = qr(A; nargout = 2)
        # Call discrete SVD():
        U, S, V = _linalg_svd(R)
        # Make U a CHEBFUN:
        U = mtimes(Q, U)
    end

    # Output only the singular values:
    if nargout < 2
        return diag(S)
    end
    return U, S, V
end

"""
    s = svdvals(A)

Singular values of a CHEBFUN (MATLAB `s = svd(A)`, see `svd`).
"""
svdvals(A::AbstractChebfun) = svd(A; nargout = 1)

"""
    Z = null(A)

Null space of an array-valued CHEBFUN (port of @chebfun/null.m): an
orthonormal basis (a matrix) for the null space of the column CHEBFUN `A`.

See also `orth`, `svd`, `rank`, `qr`.
"""
function null(A::AbstractChebfun)
    if _linalg_first(A).isTransposed
        cheb_error("CHEBFUN:CHEBFUN:null:row",
                   "NULL() only defined for column CHEBFUN objects.")
    end

    # Compute the SVD:
    U, S, V = svd(A, 0)
    s = diag(S)

    # Choose a tolerance if none is given:
    tol = _linalg_rankTol(A, s)

    # Compute the rank:
    r = count(s .> tol)

    # Select null vectors from final columns of V:
    dimV = size(V, 2)
    Z = V[:, r+1:dimV]
    return Z
end

"""
    Q = orth(A)

Array-valued CHEBFUN orthogonalization (port of @chebfun/orth.m): an
orthonormal basis for the range of the column CHEBFUN `A`.  The columns of `Q`
span the same space as the columns of `A`, `Q'*Q = I`, and the number of
columns of `Q` is the rank of `A`.

See also `null`, `svd`, `rank`, `qr`.
"""
function orth(A::AbstractChebfun)
    if _linalg_first(A).isTransposed
        cheb_error("CHEBFUN:CHEBFUN:orth:row",
                   "ORTH() only defined for column CHEBFUN objects.")
    end

    # Compute the SVD:
    U, S, V = svd(A, 0)
    s = diag(S)

    # Choose a tolerance if none is given:
    tol = _linalg_rankTol(A, s)

    # Compute the rank:
    r = count(s .> tol)

    # Select these columns of U:
    Q = extractColumns(U, 1:r)
    return Q
end

"""
    X = pinv(A)
    X = pinv(A, tol)

Pseudoinverse of a column CHEBFUN (port of @chebfun/pinv.m): a row CHEBFUN
`X` such that `A*X*A = A` and `X*A*X = X`.  Singular values of `A` below `tol`
are treated as zero (default `max(length(A)*eps(max(s)), vscale(A)*eps)`).

See also `svd`, `rank`.
"""
function pinv(A::AbstractChebfun, tol = nothing)
    if _linalg_first(A).isTransposed
        cheb_error("CHEBFUN:CHEBFUN:pinv:row",
                   "PINV only defined for column CHEBFUN objects.")
    end

    # Compute the SVD:
    U, S, V = svd(A, 0)
    s = diag(S)

    # Choose a tolerance if none is given:
    if tol === nothing
        tol = _linalg_rankTol(A, s)
    end

    # Compute the rank:
    r = count(s .> tol)

    if r == 0
        X = mtimes(0, adjoint(A))
    else
        U = extractColumns(U, 1:r)
        S = diagm(ones(r) ./ s[1:r])
        V = V[:, 1:r]
        X = mtimes(V * S, adjoint(U))
    end
    return X
end

"""
    r = rank(A)
    r = rank(A, tol)

Rank of an array-valued CHEBFUN (port of @chebfun/rank.m): an estimate of the
number of linearly independent columns (or rows) of `A`; with `tol`, the
number of singular values of `A` greater than `tol`.

See also `svd`, `qr`.
"""
function rank(A::AbstractChebfun, tol = nothing)
    # Compute the singular values:
    s = svdvals(A)

    # Choose a tolerance if none is given:
    if tol === nothing
        tol = _linalg_rankTol(A, s)
    end

    # Compute the rank:
    r = count(s .> tol)
    return r
end

"""
    cond(f)

Condition number of a CHEBFUN (port of @chebfun/cond.m): the 2-norm condition
number of `f`.

See also `svd`, `rank`.
"""
function cond(f::AbstractChebfun)
    # Compute the singular values:
    s = svd(f, 0; nargout = 1)

    # Compute the condition number:
    out = s[1] / s[end]
    return out
end

"""
    theta = subspace(A, B)

Angle between subspaces (port of @chebfun/subspace.m): the angle between the
two subspaces specified by the columns (or rows, if `A` and `B` are
transposed) of the CHEBFUN objects `A` and `B`.  If the angle is small, the
two spaces are nearly linearly dependent.

References:
[1] A. Bjorck & G. Golub, Numerical methods for computing angles between
    linear subspaces, Math. Comp. 27 (1973), pp. 579-594.
[2] P.-A. Wedin, On angles between subspaces of a finite dimensional inner
    product space, in B. Kagstrom & A. Ruhe (Eds.), Matrix Pencils, Lecture
    Notes in Mathematics 973, Springer, 1983, pp. 263-285.
[3] A. V. Knyazev and M. E. Argentati, Principal Angles between Subspaces
    in an A-Based Scalar Product: Algorithms and Perturbation Estimates.
    SIAM Journal on Scientific Computing, 23 (2002), no. 6, 2009-2041.
"""
function subspace(A, B)
    if !(A isa AbstractChebfun) || !(B isa AbstractChebfun)
        cheb_error("CHEBFUN:CHEBFUN:subspace:argin",
                   "Both A and B must be column CHEBFUN.")
    end
    if !domainCheck(A, B)
        cheb_error("CHEBFUN:CHEBFUN:subspace:domain", "Domain mismatch.")
    end
    if _linalg_first(A).isTransposed
        if !_linalg_first(B).isTransposed
            cheb_error("CHEBFUN:CHEBFUN:subspace:trans",
                       "Dimension mismatch (transpose).")
        end
        A = transpose(A)
        B = transpose(B)
    end

    # Compute orthonormal bases of A and B:
    A = orth(A)
    B = orth(B)

    # Compute the inner product:
    C = _linalg_mat(innerProduct(A, B))

    # Singular values of the inner product:
    S = svdvals(C)

    # Cosine of the angle: (see [3])
    cosTheta = minimum(S)

    # Is the angle large?
    if cosTheta < 0.8
        theta = acos(cosTheta)
    else
        # If the angle is small, recompute using sine formulation:
        if size(A, 2) < size(B, 2)
            sinTheta = norm(minus(A, mtimes(B, C')))
        else
            sinTheta = norm(minus(B, mtimes(A, C)))
        end
        theta = asin(sinTheta)
    end
    return theta
end
