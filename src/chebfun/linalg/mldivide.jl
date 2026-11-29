# Ports of @chebfun/mldivide.m and @chebfun/mrdivide.m, plus the Julia
# operators `\` and `/` with MATLAB meaning for CHEBFUN arguments.

const _LinalgNum = Union{Number,AbstractArray{<:Number}}

"""
    X = mldivide(A, B)      (= A \\ B)

Left matrix divide for CHEBFUN objects (port of @chebfun/mldivide.m).
`A\\B` in general gives the least squares solution to `A*X = B`:

* scalar `A`: `X = (1/A)*B`;
* numeric `A` (M x N), row CHEBFUN `B` (N x INF): `X` is a row CHEBFUN
  (M x INF);
* row CHEBFUN `A` (M x INF), numeric `B` (M x N): `X` is a column CHEBFUN
  (INF x N);
* column CHEBFUNs `A` (INF x N) and `B` (INF x M): `X` is an N x M matrix.

See also `mrdivide`, `ldivide`.
"""
mldivide(A::AbstractChebfun, B::Union{AbstractChebfun,_LinalgNum}) = _mldivide_chebfun(A, B)
mldivide(A::_LinalgNum, B::AbstractChebfun) = _mldivide_chebfun(A, B)

function _mldivide_chebfun(A, B)
    if _linalg_isnumeric(A) && _linalg_isscalar(A)
        # Trivial case (division by a constant):
        X = mtimes(1 / _linalg_scalar(A), B)

    elseif size(A, 1) != size(B, 1)
        cheb_error("CHEBFUN:CHEBFUN:mldivide:agree", "Matrix dimensions must agree.")

    elseif _linalg_isnumeric(A)
        # [M x N] * [N x INF] = [M x INF]:
        Q, R = qr(adjoint(B), 0; nargout = 2)
        X = mtimes(_linalg_mat(A) \ Matrix(R'), adjoint(Q))
        # X = (A\eye(size(B,1)))*B;

    elseif _linalg_first(A).isTransposed
        # [M x INF] * [INF x N] = [M x N]:
        # AX = B
        # X^* A^* = B^*
        # X^* QR = B^*
        # R^* Q^* X = B
        # X = Q(R^{-*} B)
        Q, R = qr(adjoint(A), 0; nargout = 2)
        X = mtimes(Q, Matrix(R') \ _linalg_mat(B))

    else
        # [INF x N] * [N x M] = [INF x M]:
        Q, R = qr(A, 0; nargout = 2)
        X = R \ _linalg_mat(innerProduct(Q, B))

    end
    return X
end

"""
    X = mrdivide(B, A)              (= B / A)
    X = mrdivide(B, A, "least-squares")  (or "ls")

Right matrix divide for CHEBFUN objects (port of @chebfun/mrdivide.m).
`B/A` is equivalent to `B./A` (`rdivide`).  With the flag "least-squares"
(or "ls"), `X` is the least squares solution to `X*A = B`.

See also `rdivide`, `mldivide`.
"""
mrdivide(B::AbstractChebfun, A::Union{AbstractChebfun,_LinalgNum}, flag = nothing) =
    _mrdivide_chebfun(B, A, flag)
mrdivide(B::_LinalgNum, A::AbstractChebfun, flag = nothing) = _mrdivide_chebfun(B, A, flag)

function _mrdivide_chebfun(B, A, flag = nothing)
    # Parse inputs:
    if flag === nothing
        flag = false
    else
        flag = flag isa Union{AbstractString,Symbol} &&
               lowercase(String(flag)) in ("least-squares", "ls")
    end

    if !flag  # B./A
        X = rdivide(B, A)
    else      # Least-squares solution
        X = _mrdivide_ls(B, A)
    end
    return X
end

function _mrdivide_ls(B, A)
    if _linalg_isnumeric(A) && _linalg_isscalar(A)
        if _linalg_scalar(A) == 0
            # TODO:  Return identically Inf/NaN CHEBFUN instead?
            cheb_error("CHEBFUN:CHEBFUN:mrdivide:divisionByZero", "Division by zero.")
        end
        X = _linalg_mtimes(B, 1 / _linalg_scalar(A))

    elseif size(A, 2) != size(B, 2)
        cheb_error("CHEBFUN:CHEBFUN:mrdivide:dimensions", "Matrix dimensions must agree.")

    elseif _linalg_isnumeric(A)
        # [INF x M] * [M x N] = [INF x N]:
        if _linalg_isnumeric(B)
            Q, R = _linalg_qrecon(_linalg_mat(B))
            X = Q * (R / _linalg_mat(A))
        else
            Q, R = qr(B, 0; nargout = 2)
            X = mtimes(Q, R / _linalg_mat(A))
        end
        # X = B*(eye(size(B,2))/A);

    elseif !_linalg_first(A).isTransposed
        # [M x INF] * [INF x N] = [M x N]:
        Q, R = qr(A, 0; nargout = 2)
        X = mtimes(_mrdivide_ls(B, R), adjoint(Q))

    else
        # [M x N] * [N x INF] = [M x INF]:
        # XA = B
        # A^* X^* = B^*
        # QR X^* = B^*
        # X R^* Q^* = B
        # X = (BQ)R^{-*}
        Q, R = qr(adjoint(A), 0; nargout = 2)
        X = _mrdivide_ls(mtimes(B, Q), Matrix(R'))

    end
    return X
end

# Operators with MATLAB meaning (DESIGN.md section 7): `A \ B` is MLDIVIDE and
# `B / A` is MRDIVIDE whenever a CHEBFUN is involved.
\(A::AbstractChebfun, B::AbstractChebfun) = mldivide(A, B)
\(A::AbstractChebfun, B::_LinalgNum) = mldivide(A, B)
\(A::_LinalgNum, B::AbstractChebfun) = mldivide(A, B)
/(B::AbstractChebfun, A::AbstractChebfun) = mrdivide(B, A)
/(B::AbstractChebfun, A::_LinalgNum) = mrdivide(B, A)
/(B::_LinalgNum, A::AbstractChebfun) = mrdivide(B, A)
