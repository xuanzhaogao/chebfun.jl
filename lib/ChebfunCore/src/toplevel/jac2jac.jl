# Port of jac2jac.m, cheb2jac.m and jac2cheb.m.

"""
    c_jac = jac2jac(c_jac, alpha, beta, gam, delta)

Port of jac2jac.m: convert Jacobi (alpha, beta) coefficients to Jacobi
(gam, delta) coefficients, using integer-order recurrences followed by the
fast fractional conversions of Townsend, Webb & Olver.  `c_jac` is a Vector
or a matrix (one column per function).
"""
function jac2jac(c_jac::AbstractVecOrMat, alpha::Real, beta::Real, gam::Real, delta::Real)
    C = _tomat(c_jac)
    size(C, 1) < 2 && return _fromat(Matrix{promote_type(Float64, eltype(C))}(C), c_jac)
    if all(p -> isfinite(p) && p > -1, (alpha, beta, gam, delta))
        native = _basis_convert(:jac2jac, C, alpha, beta, gam, delta)
        native === nothing || return _fromat(native, c_jac)
    end
    C = Matrix{promote_type(Float64, eltype(c_jac))}(C)
    C, A, B = _jac2jac_integerConversion(C, alpha, beta, gam, delta)
    if abs(A - gam) > 1e-15
        C = _jac2jac_fractionalConversion(C, A, B, gam)
    end
    if abs(B - delta) > 1e-15
        # Use reflection formula (linear indexing, as in MATLAB):
        C[2:2:end] = -C[2:2:end]
        C = _jac2jac_fractionalConversion(C, B, gam, delta)
        C[2:2:end] = -C[2:2:end]
    end
    return _fromat(C, c_jac)
end

function _jac2jac_fractionalConversion(v, alpha, beta, gam)
    #JACOBIFRACTIONALCONVERSION   Convert Jacobi (A,B) coefficients to
    # (A+mu,B) where |mu| < 1, using the Toeplitz-dot-Hankel structure.
    Lambda1 = z -> exp.(loggamma.(z .+ alpha .+ beta .+ 1) .- loggamma.(z .+ gam .+ beta .+ 2))
    Lambda2 = z -> exp.(loggamma.(z .+ alpha .- gam) .- loggamma.(z .+ 1))
    Lambda3 = z -> exp.(loggamma.(z .+ gam .+ beta .+ 1) .- loggamma.(z .+ beta .+ 1))
    Lambda4 = z -> exp.(loggamma.(z .+ beta .+ 1) .- loggamma.(z .+ alpha .+ beta .+ 1))

    N, numCols = size(v)       # Size of coefficients.
    if N == 1
        return v
    end
    isrealdata = isreal(v)

    # Diagonal scalings:
    D1 = (2 .* collect(0:N-1) .+ gam .+ beta .+ 1) .* Lambda3([1; 1:N-1])
    D1[1] = 1
    D2 = 1 ./ gamma(alpha - gam) .* Lambda4([1; 1:N-1])
    D2[1] = 0

    # Hankel part:
    vals = Lambda1([1; 1:2*N-1])
    vals[1] = 0
    d = vals[1:2:end]          # Diagonal of H, equivalent to diag( H )
    pivotValues = Float64[]    # Store Cholesky pivots.
    C = zeros(N, 0)            # Store Cholesky columns.
    tol = 1e-14 * log(N)       # Tolerance of low rank approx.
    mx, idx = mfindmax(d)      # Max on diagonal, first Cholesky pivot.
    while mx > tol
        newCol = vals[idx:idx+N-1]
        if size(C, 2) > 0
            newCol = newCol .- C * (C[idx, :] .* pivotValues)
        end
        push!(pivotValues, 1 / mx)                   # Append pivotValues.
        C = [C newCol]                               # Append newCol to C.
        d = d .- newCol .^ 2 ./ mx                   # Update diagonal.
        mx, idx = mfindmax(d)                        # Find next pivot.
    end
    C = C .* transpose(sqrt.(pivotValues))           # Share out scaling.

    # Toeplitz part:
    T_row = Lambda2([1; 1:N-1])
    T_row[1] = gamma(alpha - gam + 1) / (alpha - gam)
    Z = [T_row[1]; zeros(N - 1)]
    a = mfft([Z; T_row[end:-1:2]])

    # Fast Toeplitz-dot-Hankel:
    c_jac = D2 .* v
    for k in 1:numCols
        tmp1 = C .* c_jac[:, k]
        f1 = mfft(tmp1, 2 * N - 1, 1)   # fft(tmp1, 2*N-1)
        tmp2 = f1 .* a
        b = _cheb2leg_ifft(tmp2, isrealdata)
        c_jac[:, k] = D1 .* vec(sum(b[1:N, :] .* C; dims = 2))
    end

    # First row is special:
    Matrow1 = gamma(gam + beta + 2) ./ gamma(beta + 1) .* D2 .* T_row .* vals[1:N]
    c_jac[1, :] = transpose(Matrow1) * v .+ transpose(v[1, :])
    return c_jac
end

function _jac2jac_integerConversion(c_jac, alpha, beta, gam, delta)
    #JACOBIINTEGERCONVERSION   Convert Jacobi (A,B) coefficients to Jacobi
    # (A+i, B+j) coefficients for integers i and j.
    while alpha <= gam - 1
        c_jac = _jac2jac_RightJacobiConversion(c_jac, alpha, beta)
        alpha = alpha + 1
    end
    while alpha >= gam + 1
        c_jac = _jac2jac_LeftJacobiConversion(c_jac, alpha - 1, beta)
        alpha = alpha - 1
    end
    while beta <= delta - 1
        c_jac = _jac2jac_UpJacobiConversion(c_jac, alpha, beta)
        beta = beta + 1
    end
    while beta >= delta + 1
        c_jac = _jac2jac_DownJacobiConversion(c_jac, alpha, beta - 1)
        beta = beta - 1
    end
    return c_jac, alpha, beta
end

# MATLAB colon a:d:b for (possibly non-integer) a, b, reproducing MATLAB's
# rounding: the first half of the elements is a + k*d, the second half is
# computed backwards from the end point, c - k*d, and for an even number of
# intervals the middle element is (a+c)/2.
function _jac2jac_colon(a, d, b)
    a, d, b = float(a), float(d), float(b)
    if d == 0 || (a < b && d < 0) || (b < a && d > 0)
        return Float64[]
    end
    tol = 2 * eps() * max(abs(a), abs(b))
    q = (b - a) / d
    n = round(q)
    if abs(n - q) * abs(d) <= tol || abs(n - q) < 1e-10
        c = b                       # The end point is hit.
    else
        n = floor(q)
        c = a + n * d
    end
    n = Int(n)
    n < 0 && return Float64[]
    v = zeros(n + 1)
    for k in 0:fld(n, 2)
        v[1+k] = a + k * d
        v[n+1-k] = c - k * d
    end
    if iseven(n)
        v[div(n, 2)+1] = (a + c) / 2
    end
    return v
end

function _jac2jac_UpJacobiConversion(v, a, b)
    #UPJACOBICONVERSION   Convert Jacobi (A,B) coefficients to Jacobi (A,B+1).
    N, M = size(v)
    d1 = [1; (a + b + 2) / (a + b + 3); _jac2jac_colon(a + b + 3, 1, a + b + N) ./ _jac2jac_colon(a + b + 5, 2, a + b + 2 * N - 1)]   # Diagonal
    d2 = _jac2jac_colon(a + 1, 1, a + N - 1) ./ _jac2jac_colon(a + b + 3, 2, a + b + 2 * N - 1)                                   # Superdiagonal
    return d1[1:N] .* v .+ [d2 .* v[2:end, :]; zeros(eltype(v), 1, M)]   # Apply conversion matrix
end

function _jac2jac_DownJacobiConversion(v, a, b)
    #DOWNJACOBICONVERSION   Convert Jacobi (A,B+1) coefficients to Jacobi (A,B).
    N = max(size(v)...)          # (MATLAB length(v))
    topRow = [1; (a + 1) / (a + b + 2);
        (a + 1) / (a + b + 2) .* cumprod(_jac2jac_colon(a + 2, 1, a + N - 1) ./ _jac2jac_colon(a + b + 3, 1, a + b + N))]
    topRow = (-1.0) .^ (0:N-1) .* topRow
    tmp = transpose(topRow) .* transpose(v)
    vecsum = reverse(cumsum(reverse(tmp; dims = 2); dims = 2); dims = 2)
    ratios = (_jac2jac_colon(a + b + 5, 2, a + b + 2 * N - 1) ./ _jac2jac_colon(a + b + 3, 1, a + b + N)) .* (1 ./ topRow[3:end])
    ratios = [1; -(a + b + 3) / (a + 1); ratios]
    return Matrix(transpose(transpose(ratios) .* vecsum))
end

function _jac2jac_RightJacobiConversion(v, a, b)
    #RIGHTJACOBICONVERSION   Convert Jacobi (A,B) coefficients to Jacobi (A+1,B).
    v = copy(v)
    v[2:2:end] = -v[2:2:end]
    v = _jac2jac_UpJacobiConversion(v, b, a)     # Use the reflection formula.
    v[2:2:end] = -v[2:2:end]
    return v
end

function _jac2jac_LeftJacobiConversion(v, a, b)
    #LEFTJACOBICONVERSION   Convert Jacobi (A+1,B) coefficients to Jacobi (A,B).
    v = copy(v)
    v[2:2:end] = -v[2:2:end]
    v = _jac2jac_DownJacobiConversion(v, b, a)   # Use the reflection formula.
    v[2:2:end] = -v[2:2:end]
    return v
end

# ------------------------------------------------------------------ cheb2jac --

"""
    c_jac = cheb2jac(c_cheb, alpha, beta)

Port of cheb2jac.m: convert Chebyshev coefficients to Jacobi (alpha, beta)
coefficients (columns of a matrix are converted independently).
"""
function cheb2jac(c_cheb::AbstractVecOrMat, alpha::Real, beta::Real)
    C = _tomat(c_cheb)
    N = size(C, 1)          # Length of coefficients.
    if alpha == 0 && beta == 0
        c_jac = cheb2leg(C)
    elseif alpha == -0.5 && beta == -0.5
        scl = [1; cumprod(_jac2jac_colon(1 / 2, 1, 1 / 2 + N - 2) ./ collect(1:N-1))]   # P_n^(-1/2,-1/2)(1)
        c_jac = C ./ scl
    elseif N >= 2 && isfinite(alpha) && isfinite(beta) && alpha > -1 && beta > -1 &&
           (native = _basis_convert(:cheb2jac, C, alpha, beta)) !== nothing
        c_jac = native
    elseif N <= 512
        c_jac = _cheb2jac_direct(C, alpha, beta)
    else
        scl = [1; cumprod(_jac2jac_colon(1 / 2, 1, 1 / 2 + N - 2) ./ collect(1:N-1))]   # P_n^(-1/2,-1/2)(1)
        c_jac = C ./ scl
        c_jac = jac2jac(c_jac, -1 / 2, -1 / 2, alpha, beta)
    end
    return _fromat(c_jac, c_cheb)
end

function _cheb2jac_direct(c_cheb, a, b)
    #CHEB2JAC_DIRECT   Convert Cheb to Jac coeffs using the 3-term recurrence.
    N, m = size(c_cheb)                 # Number of columns.
    N = N - 1                           # Degree of polynomial.
    if N <= 0
        return c_cheb                   # Trivial case.
    end
    f = coeffs2vals(ChebTech2, [c_cheb; zeros(N, m)])   # Values on 2*N+1 Cheb grid.
    # 2*N+1 Chebyshev grid and Clenshaw-Curtis-Jacobi weights:
    w, x = _cheb2jac_ccjQuadwts(2 * N + 1, a, b)

    # Make the Jacobi-Chebyshev Vandermonde matrix:
    apb = a + b
    aa = a * a
    bb = b * b
    P = zeros(2 * N + 1, N + 1)
    P[:, 1] .= 1
    P[:, 2] = 0.5 .* (2 * (a + 1) .+ (apb + 2) .* (x .- 1))
    for k in 2:N
        k2 = 2 * k
        k2apb = k2 + apb
        q1 = k2 * (k + apb) * (k2apb - 2)
        q2 = (k2apb - 1) * (aa - bb)
        q3 = (k2apb - 2) * (k2apb - 1) * k2apb
        q4 = 2 * (k + a - 1) * (k + b - 1) * k2apb
        P[:, k+1] = ((q2 .+ q3 .* x) .* P[:, k] .- q4 .* P[:, k-1]) ./ q1
    end

    # Scaling:
    scale = zeros(N + 1)
    scale[1] = beta(a + 1, b + 1)
    for n in 0:N-1
        scale[n+2] = (2 * n + a + b + 1) * (n + a + 1) * (n + b + 1) /
                     ((n + 1) * (2 * n + a + b + 3) * (n + a + b + 1)) * scale[n+1]
    end
    scale = 2^(a + b + 1) .* scale

    # Jacobi coefficients:
    return (transpose(P) * (f .* w)) .* (1 ./ scale)
end

function _cheb2jac_ccjQuadwts(n, a, b)
    #CCJQUADWTS   Clenshaw-Curtis-Jacobi quadrature weights.
    if a == b && a == 0     # Clenshaw-Curtis
        c = 2 ./ [1; 1 .- collect(2:2:(n-1)) .^ 2]       # Standard Chebyshev moments
        c = [c; c[fld(n, 2):-1:2]]                       # Mirror for DCT via FFT
        w = real(mifft(c))                               # Interior weights
        w = [w; zeros(n - length(w))]                    # (MATLAB grows w below.)
        w1 = w[1] / 2
        w[1] = w1
        w[n] = w1                                        # Boundary weights
    elseif a == b           # Gegenbauer
        l = a + 0.5                                      # Gegenbauer parameter
        g0 = gamma(l + 0.5) * sqrt(pi) / gamma(l + 1)
        k = collect(1:fld(n - 1, 2))
        c = g0 .* [1; cumprod((k .- l .- 1) ./ (k .+ l))]   # Chebyshev moments
        c = [c; c[fld(n, 2):-1:2]]                       # Mirror for DCT via FFT
        w = real(mifft(c))                               # Interior weights
        w = [w; zeros(n - length(w))]                    # (MATLAB grows w below.)
        w1 = w[1] / 2
        w[1] = w1
        w[n] = w1                                        # Boundary weights
    else                    # Jacobi
        c = [1; (a - b) / (a + b + 2); zeros(n - 2)]     # Initialise moments
        for r in 1:n        # Recurrence relation for 3F2([r, -r, b +1 ; .5, a+b+2] ; 1 ):
            val = -(2 * (b - a) * c[r+1] + (a + b + 2 - r) * c[r]) / (a + b + 2 + r)
            if r + 2 > length(c)
                push!(c, val)            # (MATLAB grows c.)
            else
                c[r+2] = val
            end
        end
        c = 2^(a + b + 1) * gamma(a + 1) * gamma(b + 1) / gamma(a + b + 2) .* c   # Moments (with const)
        v = real(mifft([c[1:n]; c[n-1:-1:2]]))            # Mirror for DCT via FFT
        w = [v[1]; 2 .* v[2:n-1]; v[n]]                  # Rescale interior weights
    end
    x = chebpts(ChebTech2, n)                            # 2nd-kind Chebyshev points.
    return w, x
end

# ------------------------------------------------------------------ jac2cheb --

"""
    c_cheb = jac2cheb(c_jac, alpha, beta)

Port of jac2cheb.m: convert Jacobi (alpha, beta) coefficients to Chebyshev
coefficients (columns of a matrix are converted independently).
"""
function jac2cheb(c_jac::AbstractVecOrMat, alpha::Real, beta::Real)
    C = _tomat(c_jac)
    N = size(C, 1)
    if alpha == 0 && beta == 0
        c_cheb = leg2cheb(C)
    elseif N >= 2 && isfinite(alpha) && isfinite(beta) && alpha > -1 && beta > -1 &&
           (native = _basis_convert(:jac2cheb, C, alpha, beta)) !== nothing
        c_cheb = native
    elseif N <= 512
        c_cheb = _jac2cheb_direct(C, alpha, beta)
    else
        C = jac2jac(C, alpha, beta, -1 / 2, -1 / 2)
        scl = [1; cumprod(_jac2jac_colon(1 / 2, 1, 1 / 2 + N - 2) ./ collect(1:N-1))]   # P_n^(-1/2,-1/2)(1)
        c_cheb = scl .* C
    end
    return _fromat(c_cheb, c_jac)
end

function _jac2cheb_direct(c_jac, a, b)
    #JAC2CHEB_DIRECT   Convert Jacobi to Cheb coeffs using the 3-term recurrence.
    N = size(c_jac, 1) - 1               # Degree of polynomial.
    if N <= 0
        return c_jac                     # Trivial case.
    end
    x = chebpts(ChebTech1, N + 1)        # Chebyshev grid.
    # Make the Jacobi-Chebyshev Vandermonde matrix:
    apb = a + b
    aa = a * a
    bb = b * b
    P = zeros(N + 1, N + 1)
    P[:, 1] .= 1
    P[:, 2] = 0.5 .* (2 * (a + 1) .+ (apb + 2) .* (x .- 1))
    for k in 2:N
        k2 = 2 * k
        k2apb = k2 + apb
        q1 = k2 * (k + apb) * (k2apb - 2)
        q2 = (k2apb - 1) * (aa - bb)
        q3 = (k2apb - 2) * (k2apb - 1) * k2apb
        q4 = 2 * (k + a - 1) * (k + b - 1) * k2apb
        P[:, k+1] = ((q2 .+ q3 .* x) .* P[:, k] .- q4 .* P[:, k-1]) ./ q1
    end
    v_cheb = P * c_jac                   # Values on Chebyshev grid.
    return vals2coeffs(ChebTech1, v_cheb)  # Chebyshev coefficients.
end
