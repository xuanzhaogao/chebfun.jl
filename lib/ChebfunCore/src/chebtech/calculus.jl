# Calculus and linear algebra of @chebtech: sum, cumsum, diff, fracInt,
# innerProduct, qr (ported from @chebtech/*.m).

"""
    sum(f::ChebTech)       -> 1 x m Matrix (definite integral over [-1, 1])
    sum(f::ChebTech, 2)    -> chebtech (sum of the columns)

Port of @chebtech/sum.m (Clenshaw-Curtis quadrature in coefficient space).
"""
function sum(f::ChebTech, dim::Integer = 1)
    n = size(f.coeffs, 1)
    if dim == 2
        f = copy(f)
        f.coeffs = sum(f.coeffs; dims = 2)
        return f
    end
    if isempty(f)
        return Float64[]
    elseif n == 1
        return 2 .* f.coeffs
    end
    c = copy(f.coeffs)
    c[2:2:end, :] .= 0
    w = [2.0 0.0 transpose(2 ./ (1 .- (2:n-1) .^ 2))]
    return w * c
end

"""
    cumsum(f::ChebTech, dim=1)

Port of @chebtech/cumsum.m: indefinite integral with `F(-1) = 0` (dim 1), or
cumulative sum of the columns (dim 2).
"""
function cumsum(f::ChebTech, dim::Integer = 1)
    isempty(f) && return f
    f = copy(f)
    if dim == 1
        return _cumsumContinuousDim(f)
    else
        f.coeffs = cumsum(f.coeffs; dims = 2)
        return f
    end
end

function _cumsumContinuousDim(f::ChebTech)
    c = f.coeffs                                  # Chebyshev coefficients {c_r}
    n, m = size(c)
    c = [c; zeros(eltype(c), 2, m)]               # Pad with zeros
    b = zeros(eltype(c), n + 1, m)                # Initialize vector b = {b_r}
    # Compute b_(2) ... b_(n+1):
    b[3:n+1, :] = (c[2:n, :] .- c[4:n+2, :]) ./ repeat(2 .* (2:n), 1, m)
    b[2, :] = c[1, :] .- c[3, :] ./ 2             # Compute b_1
    v = ones(n)
    v[2:2:end] .= -1
    # Compute b_0 (satisfies f(-1) = 0): MATLAB's v*b(2:end,:).  (MATLAB's
    # MKL kernel for this product could not be reproduced bitwise; a BLAS
    # ddot per column agrees with it most often.)
    for j in 1:m
        bj = b[2:end, j]
        b[1, j] = eltype(b) <: Complex ? complex(dot(v, real.(bj)), dot(v, imag.(bj))) : dot(v, bj)
    end
    f = copy(f)
    f.coeffs = b
    # Simplify (as suggested in Chebfun ticket #128)
    f = simplify(f)
    # Ensure f(-1) = 0:
    lv = get(f, :lval)
    f = copy(f)
    c2 = copy(f.coeffs)
    c2[1:1, :] = c2[1:1, :] .- lv
    f.coeffs = c2
    return f
end

"""
    diff(f::ChebTech, k=1, dim=1)

Port of @chebtech/diff.m: k-th derivative (dim 1) or k-th difference across
the columns (dim 2).
"""
function diff(f::ChebTech, k = 1, dim::Integer = 1)
    isempty(f) && return f
    if k === nothing || (k isa AbstractArray && isempty(k))
        k = 1
    elseif k == 0
        return f
    end
    if dim == 1
        return _diffContinuousDim(f, Int(k))
    else
        return _diffFiniteDim(f, Int(k))
    end
end

function _diffFiniteDim(f::ChebTech, k::Int)
    if k >= size(f, 2)
        return make(typeof(f))
    end
    f = copy(f)
    f.coeffs = Base.diff(f.coeffs; dims = 2)
    for _ in 2:k
        f.coeffs = Base.diff(f.coeffs; dims = 2)
    end
    return f
end

function _diffContinuousDim(f::ChebTech, k::Int)
    c = f.coeffs
    n = size(c, 1)
    if k >= n
        return make(typeof(f), zeros(1, size(f, 2)))
    end
    for _ in 1:k
        c = _computeDerCoeffs(c)
        n -= 1
    end
    f = copy(f)
    f.coeffs = c
    return f
end

# Recurrence relation for the coefficients of the derivative.
function _computeDerCoeffs(c::AbstractMatrix)
    n, m = size(c)
    cout = zeros(eltype(c), n - 1, m)
    w = repeat(2 .* (1:n-1), 1, m)
    v = w .* c[2:end, :]
    cout[n-1:-2:1, :] = cumsum(v[n-1:-2:1, :]; dims = 1)
    cout[n-2:-2:1, :] = cumsum(v[n-2:-2:1, :]; dims = 1)
    cout[1, :] = 0.5 .* cout[1, :]
    return cout
end

"""
    fracInt(f::ChebTech, mu, b=0)

Port of @chebtech/fracInt.m: fractional integral of order `mu` (Riemann-
Liouville, base point -1) of `f` (times `(1+x)^b`), via Legendre/Jacobi
coefficients (`cheb2leg`, `jac2cheb`, `cheb2jac`).
"""
function fracInt(f::ChebTech, mu, b = 0)
    n, m = size(f)
    if m > 1
        cheb_error("CHEFBFUN:CHEBTECH:fracInt:arrayvalued",
                   "Array-valued CHEBTECH objects are not supported.")
    end
    if b == 0
        c_leg = cheb2leg(f.coeffs)
        if mu != 0.5
            c_jac = (c_leg .* beta.(collect(0:n-1) .+ 1, mu)) ./ gamma(mu)
            c_new = jac2cheb(c_jac, -mu, mu)
        else
            z = zeros(1, m)
            scl = collect(0:n-1) .+ 0.5
            c_scl = c_leg ./ (scl .* gamma(0.5))
            c_new = [c_scl; z] .+ [z; c_scl]
            D = zeros(n, n)
            for i in 1:n
                D[i, i] = 0.5
                i + 1 <= n && (D[i, i+1] = 1.0)
                i + 2 <= n && (D[i, i+2] = 0.5)
            end
            D[1, 1] = 1
            c_new = [UpperTriangular(D) \ c_new[2:end, :]; z]
        end
    else
        c_jac1 = cheb2jac(f.coeffs, 0, b)
        c_jac2 = (c_jac1 .* beta.(collect(0:n-1) .+ b .+ 1, mu)) ./ gamma(mu)
        c_new = jac2cheb(c_jac2, -mu, b + mu)
    end
    g = copy(f)
    g.coeffs = c_new
    return g
end

"""
    innerProduct(f::ChebTech, g::ChebTech)

Port of @chebtech/innerProduct.m: the L2 inner product
`int_{-1}^{1} conj(f) g`; for array-valued inputs the m x n matrix of inner
products of the columns (always a Matrix, also for scalar-valued inputs).
"""
function innerProduct(f::ChebTech, g)
    if isempty(f) || (g isa ChebTech ? isempty(g) : _isemptyval(g))
        return zeros(0, 0)
    end
    if !(g isa ChebTech)
        cheb_error("CHEBFUN:CHEBTECH:innerProduct:input",
                   "innerProduct() only operates on two CHEBTECH objects.")
    end
    n = length(f) + length(g)
    f = prolong(f, n)
    g = prolong(g, n)
    w = quadwts(typeof(f), n)
    fvalues = coeffs2vals(typeof(f), f.coeffs)
    gvalues = coeffs2vals(typeof(g), g.coeffs)
    out = (w .* fvalues)' * gvalues
    if isequal(f, g)
        # Force non-negative output if the inputs are equal:
        dout = Diagonal(diag(out))
        out = out - dout + abs.(dout)
    end
    return narrowreal(Matrix(out))
end

# Cache of the Chebyshev->Legendre maps used by qr (MATLAB `persistent`).
const _QR_CACHE = Ref{Any}(nothing)

"""
    Q = qr(f::ChebTech)
    Q, R = qr(f, outputFlag=nothing, methodFlag=nothing; nargout=2)
    Q, R, E = qr(f, outputFlag, methodFlag; nargout=3)

Port of @chebtech/qr.m: QR factorisation of an array-valued chebtech
(orthonormal columns w.r.t. the L2 inner product on [-1, 1]).
`methodFlag` is "built-in" (default; weighted QR on a Legendre grid) or
"householder" (Trefethen's Householder triangularisation).  With
`nargout=3`, `E` is a permutation matrix (or vector if `outputFlag` is
"vector" or 0).
"""
function qr(f::ChebTech, outputFlag = nothing, methodFlag = nothing; nargout::Int = 1)
    if isempty(f)
        nargout <= 1 && return f
        nargout == 2 && return f, zeros(0, 0)
        return f, zeros(0, 0), zeros(0, 0)
    end
    defaultMethod = "built-in"
    defaultOutput = "matrix"
    if methodFlag === nothing || _isemptyval(methodFlag)
        methodFlag = defaultMethod
    end
    if outputFlag === nothing || (outputFlag isa AbstractArray && isempty(outputFlag))
        outputFlag = defaultOutput
    end
    if size(f, 2) == 1
        # Trivial case: if f has only one column we simply scale it.
        R = sqrt.(innerProduct(f, f))
        Q = rdivide(f, R)
        E = 1
        nargout <= 1 && return Q
        nargout == 2 && return Q, R
        return Q, R, E
    end
    if methodFlag isa Union{AbstractString,Symbol} && lowercase(String(methodFlag)) == "householder"
        Q, R, E = _qr_householder(f, outputFlag, nargout)
    else
        Q, R, E = _qr_builtin(f, outputFlag, nargout)
    end
    nargout <= 1 && return Q
    nargout == 2 && return Q, R
    return Q, R, E
end

_isvectorflag(flag) = (flag isa Union{AbstractString,Symbol} && lowercase(String(flag)) == "vector") ||
                      (flag isa Number && flag == 0)

# Weighted QR with Gauss-Legendre weights.
function _qr_builtin(f::ChebTech, outputFlag, nargout)
    n, m = size(f)
    T = typeof(f)
    if n < m
        f = prolong(f, m)
        n = m
    end
    E = nothing
    if n <= 4000
        cache = _QR_CACHE[]
        if cache === nothing || cache[1] != n || cache[2] != T
            xc = chebpts(T, n)
            vc = barywts(T, n)
            xl, wl, vl = legpts(n; nargout = 3)
            wl = vec(wl)
            P = barymat(xl, xc, vc)           # Chebyshev values -> Legendre values.
            W = Diagonal(sqrt.(wl))           # Weighted QR with Gauss-Legendre weights.
            Winv = Diagonal(1 ./ sqrt.(wl))   # Undo the weighting used for QR.
            Pinv = barymat(xc, xl, vec(vl))   # Revert to Chebyshev grid.
            WP = W * P
            invWP = Pinv * Winv
            _QR_CACHE[] = (n, T, WP, invWP)
        else
            WP = cache[3]
            invWP = cache[4]
        end
        values = coeffs2vals(T, f.coeffs)
        converted = WP * values
        if nargout == 3
            F = qr(converted, ColumnNorm())
            Q = Matrix(F.Q)[:, 1:m]
            R = F.R
            E = F.p
            if !_isvectorflag(outputFlag)
                I = eye(m)
                E = I[:, E]
            end
        else
            F = qr(converted)
            Q = Matrix(F.Q)[:, 1:m]
            R = Matrix(F.R)
        end
        s = sign.(diag(R))
        s[s .== 0] .= 1
        S = Diagonal(s)
        Q = invWP * Q * S                     # Fix Q.
        Q_coeffs = vals2coeffs(T, Q)          # Compute new coefficients.
        R = S * R                             # Fix R.
    else
        x, wl, _, th = legpts(n; nargout = 4)
        wl = vec(wl)
        W = Diagonal(sqrt.(wl))
        Winv = Diagonal(1 ./ sqrt.(wl))
        if nargout == 3
            converted = W * chebfun_ndct(f.coeffs)
            F = qr(converted, ColumnNorm())
            Q = Matrix(F.Q)[:, 1:m]
            R = F.R
            E = F.p
            if !_isvectorflag(outputFlag)
                I = eye(m)
                E = I[:, E]
            end
        else
            converted = W * chebfun_ndct(x, f.coeffs, th)
            F = qr(converted)
            Q = Matrix(F.Q)[:, 1:m]
            R = Matrix(F.R)
        end
        s = sign.(diag(R))
        s[s .== 0] .= 1
        S = Diagonal(s)
        Q = Winv * Q * S                      # Fix Q (still on the Legendre grid).
        Q_coeffs = leg2cheb(chebfun_idlt(Q))  # Chebyshev coefficients.
        R = S * R
    end
    f = copy(f)
    f.coeffs = Q_coeffs
    return f, Matrix(R), E
end

# Householder QR (L. N. Trefethen, "Householder triangularization of a
# quasimatrix", IMA J. Numer. Anal. 30 (2010)).
function _qr_householder(f::ChebTech, flag, nargout)
    n, numCols = size(f)
    T = typeof(f)
    tol = eps() * mmaximum(vec(vscale(f)))
    # Make the discrete analog of A:
    newN = 2 * max(n, numCols)
    A = get(prolong(f, newN), :values)
    x = chebpts(T, newN)
    w = quadwts(T, newN)
    # Define the inner product as an anonymous function:
    # (MATLAB narrows conj(f).*g to real when its imaginary parts vanish, as
    # they do for f == g, so that e.g. sqrt(ip(v, v)) is real.)
    ip = (f, g) -> transpose(w) * narrowreal(conj.(f) .* g)
    # Generate a discrete E (Legendre-Chebyshev-Vandermonde matrix) directly:
    E = ones(size(A))
    E[:, 2] = x
    for k in 3:numCols
        E[:, k] = ((2k - 3) .* x .* E[:, k-1] .- (k - 2) .* E[:, k-2]) ./ (k - 1)
    end
    for k in 1:numCols
        E[:, k] = E[:, k] .* sqrt((2k - 1) / 2)
    end
    # Call the abstract QR:
    Q, R = abstractQR(A, E, ip, v -> norm(v, Inf), tol)
    # Revert to coefficients:
    f = copy(f)
    c = vals2coeffs(T, Q)
    f.coeffs = c[1:div(newN, 2), :]
    Eperm = nothing
    if nargout == 3
        if _isvectorflag(flag) && !(flag isa Number)
            Eperm = collect(1:numCols)
        else
            Eperm = eye(numCols)
        end
    end
    return f, R, Eperm
end
