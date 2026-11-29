# Private helpers shared by the files of the linalg group (@chebfun linear
# algebra: qr, svd, null, orth, pinv, rank, cond, lu, mldivide, mrdivide,
# subspace, gmres, ...).

# MATLAB `A(1)`: the first chebfun of a quasimatrix (or the chebfun itself).
_linalg_first(A::ChebFun) = A
_linalg_first(A::Quasimatrix) = A.columns[1]

# A numeric value seen as a MATLAB matrix (a scalar is 1 x 1, a vector is a
# column).
_linalg_mat(x::Number) = fill(x, 1, 1)
_linalg_mat(x::AbstractVector) = reshape(collect(x), :, 1)
_linalg_mat(x::AbstractMatrix) = Matrix(x)

# MATLAB `isscalar` for a numeric argument.
_linalg_isscalar(x) = x isa Number || (x isa AbstractArray{<:Number} && length(x) == 1)
_linalg_scalar(x) = x isa Number ? x : first(x)

# MATLAB `isnumeric`.
_linalg_isnumeric(x) = x isa Number || x isa AbstractArray{<:Number}

# MATLAB `*` where either operand may be numeric or a CHEBFUN.
_linalg_mtimes(a, b) = (_linalg_isnumeric(a) && _linalg_isnumeric(b)) ? a * b : mtimes(a, b)

"""
    _linalg_svd(R) -> (U, S, V)

MATLAB `[U, S, V] = svd(R, 0)` of a numeric matrix (economy SVD with `S` a
diagonal Matrix).
"""
function _linalg_svd(R)
    F = svd(_linalg_mat(R))
    return F.U, diagm(F.S), F.V
end

"""
    _linalg_qrfull(H) -> (P, R)

MATLAB `[P, R] = qr(H)` of a numeric matrix (full QR: `P` is square, `R` has
the size of `H`).
"""
function _linalg_qrfull(H::AbstractMatrix)
    m, n = size(H)
    F = qr(H)
    T = eltype(F.factors)
    P = F.Q * Matrix{T}(I, m, m)
    R = zeros(T, m, n)
    k = min(m, n)
    R[1:k, :] = F.R
    return P, R
end

"""
    _linalg_qrecon(B) -> (Q, R)

MATLAB `[Q, R] = qr(B, 0)` of a numeric matrix (economy QR).
"""
function _linalg_qrecon(B::AbstractMatrix)
    F = qr(B)
    m, n = size(B)
    T = eltype(F.factors)
    Q = F.Q * Matrix{T}(I, m, min(m, n))
    return Q, Matrix(F.R)
end

# MATLAB vscale(A) of a chebfun is always a scalar.
_linalg_vscale(A) = (v = vscale(A); v isa Number ? v : maximum(v))

# Default rank tolerance used by null, orth, pinv and rank:
#   tol = max(length(A)*eps(max(s)), vscale(A)*eps)
_linalg_rankTol(A, s) = max(length(A) * eps(maximum(s)), _linalg_vscale(A) * eps())
