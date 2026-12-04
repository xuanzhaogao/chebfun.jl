# Port of @chebfun/qr.m.

"""
    Q = qr(A)
    Q, R = qr(A; nargout = 2)
    Q, R = qr(A, 0; nargout = 2)

QR factorization of an array-valued CHEBFUN (port of @chebfun/qr.m).  `A` is
a column CHEBFUN (or quasimatrix) with n columns; `Q` is a column CHEBFUN with
n orthonormal columns and `R` an n x n upper triangular Matrix such that
`A = Q*R`.  (`R` is always a Matrix, 1 x 1 for a single column.)

As for the lower layers (chebtech, bndfun), `nargout = 1` (the default)
returns `Q` only, `nargout = 2` returns `(Q, R)`.

See also `svd`, `mrdivide`, `rank`.
"""
function qr(A::AbstractChebfun, econ = nothing; nargout::Int = 1)
    # Check inputs:
    if econ !== nothing && !(econ isa AbstractArray && isempty(econ)) && econ != 0
        cheb_error("CHEBFUN:CHEBFUN:qr:twoargs",
                   "Use qr(A) or qr(A, 0) for QR decomposition of an array-valued " *
                   "CHEBFUN or quasimatrix")
    elseif _linalg_first(A).isTransposed
        cheb_error("CHEBFUN:CHEBFUN:qr:transpose",
                   "CHEBFUN QR works only for column CHEBFUN objects.")
    elseif !all(isfinite, _linalg_first(A).domain)
        cheb_error("CHEBFUN:CHEBFUN:qr:infdomain",
                   "CHEBFUN QR does not support unbounded domains.")
    end

    numCols = numColumns(A)
    if numCols == 1
        # Trivial case: If A has only one column we simply scale it.
        R = sqrt.(_linalg_mat(innerProduct(A, A)))
        if R[1] != 0
            Q = rdivide(A, R[1])
        else
            d = 1 ./ sqrt.(diff(_linalg_first(A).domain))
            Q = plus(length(d) == 1 ? d[1] : permutedims(d), times(0, A))
        end
        return nargout <= 1 ? Q : (Q, R)
    end

    # Attempt to convert to an array-valued CHEBFUN:
    A, isArrayValued = quasi2cheb(A; nargout = 2)

    if isArrayValued && length(A.funs) == 1
        # Array-valued CHEBFUN with a single FUN.

        # Call QR at the FUN level:
        Q, R = qr(A.funs[1]; nargout = 2)
        Q = chebfun(Fun[Q])
        R = _linalg_mat(R)

    elseif isArrayValued
        # Array-valued CHEBFUN with multiple FUNS.

        #%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        # Developer note:
        #   Here we essentially use a panel-factored QR which allows us to do a
        #   QR factorization on each fun individually and then combine the
        #   result.  Here's an example of this in a 2-FUN case:
        #    [A1] = [Q1*R^1] = [Q1 0][R^1] = [Q1 0][Q^1 ~][R] = [Q1*Q^1]R
        #    [A2] 1 [Q2*R^2]   [0 Q2][R^2] 2 [0 Q2][Q^2 ~][0] 3 [Q2*Q^2]
        #                                  ^
        #                     here [Q^:=Qhat, R] = qr(Rhat:=[R^1;R^2])
        #%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        numFuns = length(A.funs)

        # Step 1: Perform QR on each piece.
        Qc = Vector{Any}(undef, numFuns)
        Rhat = Vector{Matrix}(undef, numFuns)
        for k in 1:numFuns
            Qk, Rk = qr(A.funs[k]; nargout = 2)
            Qc[k] = Qk
            Rhat[k] = _linalg_mat(Rk)
        end

        # Step 2: Compute [Qhat, R] = qr(Rhat),
        Qhat, R = _linalg_qrfull(reduce(vcat, Rhat))
        R = R[1:numCols, :]          # Extract first block row.
        Qhat = Qhat[:, 1:numCols]    # Extract first block column.

        # Step 2b: Ensure the diagonal is non-negative. (A = QR = (Q*S)*(S*R))
        s = sign.(diag(R))
        s[s .== 0] .= 1
        S = Diagonal(s)
        Qhat = Qhat * S
        R = Matrix(S * R)

        # Step 2c: Separate the segments of Qhat back into a cell.
        m = [size(v, 1) for v in Rhat]   # m(k) = length of A.FUN{k}.
        ends = cumsum(m)
        starts = ends .- m .+ 1

        # Step 3: Fold Qhat back in to Q.
        funs = Fun[mtimes(Qc[k], Qhat[starts[k]:ends[k], :]) for k in 1:numFuns]

        # Construct a new CHEBFUN from the computed FUNS:
        Q = chebfun(funs)

    else
        # Quasimatrix case (tricky/slow):

        #%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        # Developer note:
        #   Currently (5th Feb 2016) the only way this is reachable is in the
        #   case of a quasimatrix consisting of SINGFUN or DELTAFUN objects,
        #   neither of which return anything sensible when we attempt to
        #   compute a QR factorization.  This case is not tested (which is OK).
        #%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        # Legendre-Vandermonde matrix:
        L = legpoly(collect(0:numCols-1), domain(A), "norm", 1)
        # Convert so that L is also quasimatrix:
        L = cheb2quasi(L)
        # Call abstract QR:
        Q, R = abstractQR(A, L, innerProduct, normest)

    end

    return nargout <= 1 ? Q : (Q, R)
end

"""
    Q, R = abstractQR(A::Quasimatrix, E::Quasimatrix, myInnerProduct, myNorm=norm, tol=eps())

Port of abstractQR.m for quasimatrix arguments (MATLAB `A(:,k)` are the
columns `A.columns[k]`).  See the numeric method in src/toplevel/misc.jl.
"""
function abstractQR(A::Quasimatrix, E::Quasimatrix, myInnerProduct, myNorm = norm, tol = eps())
    # Pre-allocate the matrices R and V:
    numCols = length(A.columns)
    A = copy(A)
    E = copy(E)
    R = zeros(ComplexF64, numCols, numCols)
    V = copy(A)                  # cols of V will store Householder vectors
    _sc(x) = x isa Number ? x : first(x)

    # Trefethen's stuff:
    for k in 1:numCols
        # Indices of the previous and following columns:
        Iv = 1:k-1
        J = k+1:numCols

        # Scale:
        scl = max(myNorm(E.columns[k]), myNorm(A.columns[k]))

        # Multiply the kth column of A with the basis in E:
        ex = _sc(myInnerProduct(E.columns[k], A.columns[k]))
        aex = abs(ex)

        # Adjust the sign of the kth column in E:
        if aex < tol * scl
            s = 1
        else
            s = -sign(ex / aex)
        end
        E.columns[k] = mtimes(E.columns[k], s)

        # Compute the norm of the kth column of A:
        r = sqrt(_sc(myInnerProduct(A.columns[k], A.columns[k])))
        R[k, k] = r

        # Compute the reflection v:
        v = minus(mtimes(r, E.columns[k]), A.columns[k])

        # Make it more orthogonal:
        for i in Iv
            ev = _sc(myInnerProduct(E.columns[i], v))
            v = minus(v, mtimes(E.columns[i], ev))
        end

        # Normalize:
        nv = sqrt(_sc(myInnerProduct(v, v)))
        if nv < tol * scl
            v = E.columns[k]
        else
            v = rdivide(v, nv)
        end

        # Store:
        V.columns[k] = v

        # Subtract v from the remaining columns of A:
        for j in J
            # Apply the Householder reflection:
            av = _sc(myInnerProduct(v, A.columns[j]))
            A.columns[j] = minus(A.columns[j], mtimes(mtimes(2, v), av))

            # Compute other nonzero entries in the current row and store them:
            rr = _sc(myInnerProduct(E.columns[k], A.columns[j]))
            R[k, j] = rr

            # Subtract off projections onto the current vector E(:,k):
            A.columns[j] = minus(A.columns[j], mtimes(E.columns[k], rr))
        end
    end

    # Form Q from the columns of V:
    Q = E
    for k in numCols:-1:1
        for j in k:numCols
            # Apply the reflection again:
            vq = _sc(myInnerProduct(V.columns[k], Q.columns[j]))
            Q.columns[j] = minus(Q.columns[j], mtimes(2, mtimes(V.columns[k], vq)))
        end
    end

    return Q, narrowreal(R)
end
