# MATLAB-semantics helpers needed by the @chebfun "approx" group (aaa,
# aaatrig, minimax, cf, chebpade, trigpade, trigremez, ratinterp,
# trigratinterp).  Included from src/chebfun/include_approx.jl.

"""
    U, s, V = msvd0(A)

MATLAB `[U, S, V] = svd(A, 0)`: economy-size SVD when `A` has more rows than
columns, full SVD otherwise (MATLAB only economises for m > n).  `s` is the
vector of singular values (`diag(S)`).
"""
function msvd0(A::AbstractMatrix)
    m, n = size(A)
    if m == 0 || n == 0
        T = promote_type(eltype(A), Float64)
        return Matrix{T}(I, m, min(m, n)), zeros(real(T), 0), Matrix{T}(I, n, n)
    end
    F = svd(Matrix(A); full = m < n)
    return F.U, F.S, F.V
end

"""
    Z = mnull(A)

MATLAB `null(A)` (documented behaviour): an orthonormal basis of the null
space of `A`, from the singular value decomposition of `A`.  Singular values
at or below `max(size(A)) * eps(norm(A))` are treated as zero.  (Implemented
from the documentation; checked against MATLAB outputs.)
"""
function mnull(A::AbstractMatrix)
    m, n = size(A)
    T = promote_type(eltype(A), Float64)
    if m == 0 || n == 0
        return Matrix{T}(I, n, n)
    end
    any(x -> !isfinite(x), A) &&
        cheb_error("MATLAB:null:matrixWithNaNInf", "Input to NULL must not contain NaN or Inf.")
    F = svd(Matrix{T}(A); full = true)
    s = F.S
    tol = max(m, n) * eps(maximum(s))
    r = count(>(tol), s)
    return F.V[:, r+1:n]
end

"""
    w = mconv(u, v)

MATLAB `conv(u, v)` for vectors (full convolution, length
`length(u) + length(v) - 1`), returned as a Vector.
"""
function mconv(u::AbstractVector, v::AbstractVector)
    m, n = length(u), length(v)
    T = promote_type(eltype(u), eltype(v))
    (m == 0 || n == 0) && return zeros(T, 0)
    w = zeros(T, m + n - 1)
    for k in 1:m+n-1
        s = zero(T)
        for j in max(1, k - n + 1):min(k, m)
            s += u[j] * v[k-j+1]
        end
        w[k] = s
    end
    return w
end
mconv(u::Number, v::AbstractVector) = mconv([u], v)
mconv(u::AbstractVector, v::Number) = mconv(u, [v])

"""
    a = mpolyder(u)

MATLAB `polyder(u)` with one input (documented behaviour): coefficients
(descending powers) of the derivative of the polynomial with coefficients
`u`, without leading zeros; `[0]` for a constant polynomial.
"""
function mpolyder(u::AbstractVector)
    nu = length(u)
    T = promote_type(eltype(u), Float64)
    d = T[(nu - k) * u[k] for k in 1:nu-1]    # derivative, descending powers
    k1 = findfirst(!=(0), d)
    return k1 === nothing ? zeros(T, 1) : d[k1:end]
end

"""
    mrecip(z)

MATLAB `1./z` for a scalar: as in MATLAB, a complex zero gives `Inf + 0i`
(Julia's `1/(0.0 + 0.0im)` is `NaN + NaN*im`).
"""
mrecip(z::Real) = 1 / float(z)
mrecip(z::Complex) = iszero(z) ? complex(Inf, 0.0) : 1 / z

"""
    mstrncmpi(s, t, n)

MATLAB `strncmpi(s, t, n)`: true iff `s` is a string (or Symbol) whose first
`n` characters equal those of `t`, ignoring case.
"""
function mstrncmpi(s, t::AbstractString, n::Integer)
    (s isa AbstractString || s isa Symbol) || return false
    s = lowercase(String(s))
    t = lowercase(t)
    (length(s) >= n && length(t) >= n) || return s == t
    return first(s, n) == first(t, n)
end
