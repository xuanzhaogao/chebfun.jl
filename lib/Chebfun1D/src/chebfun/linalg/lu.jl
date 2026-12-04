# Port of @chebfun/lu.m.

"""
    L, U, p = lu(A)

LU factorization of a quasimatrix (port of @chebfun/lu.m).  `U` is an upper
triangular matrix and `L` a "psychologically" lower triangular quasimatrix
(array-valued column CHEBFUN) such that `A = L*U`.  Here `A` is a column
quasimatrix.  `p` holds the pivot locations, so that `L(p)` (the values of `L`
at the points `p`) is a lower triangular matrix.  (MATLAB `[L, U] = lu(A)`
simply ignores `p`.)

For more information about the factorization: A. Townsend and L. N.
Trefethen, Continuous analogues of matrix factorizations, Proc. R. Soc. A 471
(2015).

See also `qr`.
"""
function lu(A::AbstractChebfun, varargin...)
    # Empty check:
    if isempty(A)
        L = chebfun()
        U = zeros(0, 0)
        p = Float64[]
        return L, U, p
    end

    if _linalg_first(A).isTransposed
        cheb_error("CHEBFUN:CHEBFUN:lu:sizes",
                   "CHEBFUN LU works only for column CHEBFUN objects.")
    end

    L = A
    nc = Int(size(L, 2))
    U = zeros(nc, nc)
    p = fill(NaN, nc)
    # Do GE with partial pivoting:
    for j in 1:Int(size(A, 2))
        Acol = extractColumns(A, j)

        # find maximum absolute entry:
        vals, pos = minandmax(Acol)
        idx = mfindmax(abs.(vec(vals)))[2]
        pos = vec(pos)[idx]
        mx = _linalg_scalar(feval(Acol, pos))
        Arow = vec(feval(A, pos))

        if pos in p
            cheb_error("CHEBFUN:CHEBFUN:lu:pivot",
                       "Duplicated pivot location, likely due to ill-conditioning.")
        end

        # Store upper-triangular part:
        if eltype(Arow) <: Complex && eltype(U) <: Real
            U = complex(U)
        end
        U[j, :] = Arow
        if j == 1
            L = mrdivide(Acol, mx)
        else
            L = horzcat(L, mrdivide(Acol, mx))
        end

        # Do one step of GE:
        A = minus(A, mrdivide(mtimes(Acol, permutedims(Arow)), mx))

        # store pivot locations:
        p[j] = pos
    end

    # Make upper-triangular even with rounding errors:
    U = triu(U)

    return L, U, p
end
