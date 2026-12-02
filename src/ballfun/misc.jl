# Port of @ballfun/solharm.m, rotate.m, diskfun.m, spherefun.m,
# projectOntoBMCIII.m and scan.m.

# ---------------------------------------------------------------- solharm ---
"""
    f = ballfun_solharm(l, m)
    f = ballfun_solharm(l, m, "complex")

Solid harmonics (port of the static method `ballfun.solharm`).

`ballfun_solharm(l, m)` is the real-valued solid harmonic of degree l and
order m, normalized in L2 on the unit ball (`r^l Y_l^m(lambda, theta)`
times a normalization constant).  With the flag "complex", the complex
solid harmonic.
"""
function ballfun_solharm(l::Integer, m::Integer, varargin...)
    nargin = 2 + length(varargin)
    if nargin == 2
        # Compute the real solid harmonic
        F = _ballfun_complex_solharm(l, abs(m))
        pos = abs(max(0, sign(m + 1)))
        F = copy(F)
        F[:, 1, :] = (-1.0)^(1 - pos) .* F[:, 2*abs(m)+1, :]
        F = ((-im)^(1 - pos)) .* F ./ (1 + (m != 0))
        return ballfun(F, "coeffs")
    elseif nargin > 2 && _ballfun_streq(varargin[1], "complex")
        F = _ballfun_complex_solharm(l, m) ./ sqrt(1 + (abs(m) > 0))
        return ballfun(F, "coeffs")
    else
        cheb_error("CHEBFUN:BALLFUN:solharm:input", "Unrecognized inputs.")
    end
end

# Compute the complex solid harmonic of degree l and order m.
function _ballfun_complex_solharm(l::Integer, m::Integer)
    if l < abs(m)
        cheb_error("CHEBFUN:BALLFUN:solHarm", "Degree must be >= order for solid harmonic ")
    end

    # Size of the coefficient tensor
    S = (l + 1, 2 * abs(m) + 1, 2 * l + 1)

    # Normalized Legendre polynomial in theta
    Plm = _ballfun_normalized_legendre(l, abs(m))
    if m < 0
        Plm = (-1.0)^m .* Plm
    end
    Plm = Plm .* sqrt(2 * l + 3)

    # Chebyshev coefficients of r^l
    r = chebpts(l + 1, [-1, 1])
    monomial = mpower(r, l)
    monomial = vals2coeffs(ChebTech2, monomial)

    F = zeros(ComplexF64, S)
    F[:, abs(m)+m+1, :] = reshape(monomial * transpose(Plm), l + 1, 1, 2 * l + 1)
    return F
end

# Normalized Legendre function P_l^m(cos(theta)) (Fourier coefficients in
# theta), computed by the three-term recurrence.
function _ballfun_normalized_legendre(l_max::Integer, m_max::Integer)
    p = 2 * l_max + 1
    th = pi .* trigpts(p)
    CosTh = cos.(th)

    # Initialize the recurrence
    Pold = ones(p)
    for m in 1:m_max
        Pold = sqrt((2 * m + 1) / (2 * m - (m == 1))) .* Pold
    end
    Poldold = zeros(p)

    # Recurrence relation in l
    for l in m_max+1:l_max
        anm = sqrt((4 * l^2 - 1) / ((l - m_max) * (l + m_max)))
        bnm = sqrt((2 * l + 1) * (l + m_max - 1) * (l - m_max - 1) /
                   ((l - m_max) * (l + m_max) * (2 * l - 3)))
        Pl = anm .* CosTh .* Pold .- bnm .* Poldold
        Poldold = Pold
        Pold = Pl
    end

    # Normalization
    Pold = (-1.0)^m_max .* mpower(sin.(th), m_max) .* Pold ./ sqrt(4 * pi)

    # Convert to Fourier coefficients
    return vec(vals2coeffs(TrigTech, Pold))
end

# ----------------------------------------------------------------- rotate ---
"""
    g = rotate(f, phi)
    g = rotate(f, phi, theta)
    g = rotate(f, phi, theta, psi)

Rotate a BALLFUN using Euler angles (port of @ballfun/rotate.m).

`rotate(f, phi, theta, psi)` rotates f using the Euler angles phi, theta and
psi with the ZXZ convention: rotate first about the z-axis by an angle phi,
then about the (original) x-axis by an angle 0 <= theta <= pi, then about
the new z-axis by an angle psi.
"""
function rotate(f::BallFun, phi = nothing, theta = 0, psi = 0)
    if isempty(f)
        return f
    end
    if phi === nothing
        return f
    end

    m, n, p = size(f)

    # Using this sampling we should exactly recover the rotated f.
    P = max(n, p)
    N = P + mod(P, 2)         # Number of columns must be even.
    P = cld(P, 2) + 2
    P = P + mod(P, 2)

    # Sample at a grid on the sphere
    lamv = trigpts(N, [-pi, pi])
    thv = linspace(0, pi, P)
    lam = [lamv[j] for i in 1:P, j in 1:N]
    th = [thv[i] for i in 1:P, j in 1:N]

    # Set the values at the poles to 0
    lam[1, :] .= 0
    lam[P, :] .= 0

    # Cartesian coordinates of the grid points
    x = cos.(lam) .* sin.(th)
    y = sin.(lam) .* sin.(th)
    z = cos.(th)

    # Rotation matrices (ZXZ Euler angles)
    D = [cos(phi) sin(phi) 0; -sin(phi) cos(phi) 0; 0 0 1]
    C = [1 0 0; 0 cos(theta) sin(theta); 0 -sin(theta) cos(theta)]
    B = [cos(psi) sin(psi) 0; -sin(psi) cos(psi) 0; 0 0 1]
    R = B * C * D

    # Rotated points
    u = R[1, 1] .* x .+ R[1, 2] .* y .+ R[1, 3] .* z
    v = R[2, 1] .* x .+ R[2, 2] .* y .+ R[2, 3] .* z
    w = R[3, 1] .* x .+ R[3, 2] .* y .+ R[3, 3] .* z

    S = [_ballfun_cart2sph(u[i], v[i], w[i]) for i in eachindex(u)]
    lam = reshape([s[1] for s in S], size(u))
    th = reshape([s[2] for s in S], size(u))
    th = pi / 2 .- th  # Adjust elevation angle since matlab uses latitude.

    # m, n and p must be odd
    m = m + (1 - mod(m, 2))
    n = n + (1 - mod(n, 2))
    p = p + (1 - mod(p, 2))
    F = coeffs3(f, m, n, p)

    # Values in r (Chebyshev values), coefficients in lambda and theta
    F = copy(F)
    for k in 1:p
        F[:, :, k] = coeffs2vals(ChebTech2, F[:, :, k])
    end
    F = F[cld(m, 2):end, :, :]
    m = cld(m, 2)
    F = permutedims(F, (2, 3, 1))

    # Evaluate each radial slice at the rotated grid
    G = zeros(ComplexF64, N, P, m)
    for k in 1:m
        Fk = F[:, :, k]
        G[:, :, k] = transpose(_ballfun_fastSphereEval(permutedims(Fk), lam, th))
    end
    G = permutedims(G, (3, 1, 2))
    return ballfun(narrowreal(G))
end

# Evaluate a function on the sphere given by its Fourier--Fourier
# coefficients f (theta modes x lambda modes) at the points (lambda, theta)
# with a NUFFT-type algorithm (fastSphereEval in rotate.m).
function _ballfun_fastSphereEval(f::AbstractMatrix, lambda::AbstractMatrix, theta::AbstractMatrix)
    tol = 10 * eps()
    lambda = -lambda ./ (2 * pi)
    theta = -theta ./ (2 * pi)
    M, N = size(lambda)
    m, n = size(f)

    # Low rank form of the coefficients (C*D*R.')
    C = f
    D = Matrix{Float64}(I, n, n)
    R = Matrix{Float64}(I, n, n)
    rk = size(D, 1)

    lambda = vec(lambda)
    theta = vec(theta)

    # Nearest grid points
    xj = mround.(n .* lambda) ./ n
    xt = mod.(Int.(mround.(n .* lambda)), n) .+ 1
    yj = mround.(m .* theta) ./ m
    yt = mod.(Int.(mround.(m .* theta)), m) .+ 1

    mm = collect(-(m ÷ 2):(m ÷ 2))
    nn = collect(-(n ÷ 2):(n ÷ 2))

    # Approximation of exp(-2*pi*1i*er*mm) in theta
    er = m .* (theta .- yj)
    gam = norm(er, Inf)
    xi = log(log(10 / tol) / gam / 7)
    lw = xi - log(xi) + log(xi) / xi + 0.5 * log(xi)^2 / xi^2 - log(xi) / xi^2
    K1 = ceil(Int, 5 * gam * exp(lw))
    Dy = Diagonal([ComplexF64(im)^k for k in 0:K1-1])
    invDy = Diagonal([(1 / ComplexF64(im))^k for k in 0:K1-1])
    U1 = real.(_ballfun_chebT(K1 - 1, er ./ gam) * _ballfun_besselCoeffs(K1, gam) * Dy)
    V1 = _ballfun_chebT(K1 - 1, 2 .* mm ./ m) * invDy

    # Approximation of exp(-2*pi*1i*er*nn) in lambda
    er = n .* (lambda .- xj)
    gam = norm(er, Inf)
    xi = log(log(10 / tol) / gam / 7)
    lw = xi - log(xi) + log(xi) / xi + 0.5 * log(xi)^2 / xi^2 - log(xi) / xi^2
    K2 = ceil(Int, 5 * gam * exp(lw))
    Dx = Diagonal([ComplexF64(im)^k for k in 0:K2-1])
    invDx = Diagonal([(1 / ComplexF64(im))^k for k in 0:K2-1])
    U2 = real.(_ballfun_chebT(K2 - 1, er ./ gam) * _ballfun_besselCoeffs(K2, gam) * Dx)
    V2 = _ballfun_chebT(K2 - 1, 2 .* nn ./ n) * invDx

    # FFTs of the columns and rows
    FFT_cols = zeros(ComplexF64, m, rk, K1)
    for s in 1:K1
        CV1 = C .* V1[:, s]
        FFT_cols[:, :, s] = mfft(ifftshift(CV1, 1))
    end
    FFT_rows = zeros(ComplexF64, rk, n, K2)
    for r in 1:K2
        RV2 = permutedims(R .* V2[:, r])
        FFT_rows[:, :, r] = D * mfft(ifftshift(RV2, 2), nothing, 2)
    end

    # Put the pieces together
    XX = permutedims(FFT_rows, (1, 3, 2))
    YY = permutedims(FFT_cols, (3, 2, 1))
    X = [XX[:, :, k] for k in 1:n]
    Y = [YY[:, :, k] for k in 1:m]

    ii = yt
    jj = xt
    rowsij = [(ii[k], jj[k]) for k in eachindex(ii)]
    c = sort(unique(rowsij))
    ic = [searchsortedfirst(c, t) for t in rowsij]
    Y = Y[[t[1] for t in c]]
    X = X[[t[2] for t in c]]
    idic = sortperm(ic; alg = MergeSort)
    srt_ic = ic[idic]
    breaks = findall(!iszero, diff(srt_ic))
    push!(breaks, length(idic)) # Include the endpoint
    cnt = 1
    ov = ones(K2)
    vals = zeros(ComplexF64, M, N) # Allocate storage for output.
    for idx in eachindex(c)
        kk = idic[cnt:breaks[idx]]
        A = U1[kk, :] * Y[idx]
        vals[kk] = (U2[kk, :] .* (A * X[idx])) * ov
        cnt = breaks[idx] + 1
    end
    return vals
end

# Coefficients of the Chebyshev expansion of exp(...) in terms of Bessel
# functions (besselCoeffs in rotate.m).
function _ballfun_besselCoeffs(K::Integer, gam)
    arg = -gam * pi / 2
    cfs = zeros(ComplexF64, K, K)
    for q in 0:K-1, p in 0:K-1
        # The entries with p + q odd are set to zero (as in MATLAB):
        if iseven(p + q)
            cfs[p+1, q+1] = 4 * ComplexF64(im)^q * besselj((p + q) ÷ 2, arg) *
                            besselj((q - p) ÷ 2, arg)
        end
    end
    cfs[1, :] = cfs[1, :] ./ 2
    cfs[:, 1] = cfs[:, 1] ./ 2
    return cfs
end

# The Chebyshev polynomials T_0, ..., T_n at the points x (chebT in rotate.m).
function _ballfun_chebT(n::Integer, x::AbstractVector)
    N = length(x)
    T = zeros(N, n + 1)
    T[:, 1] .= 1
    if n == 1
        return T
    end
    if n == 0
        T = [T zeros(N)]
    end
    T[:, 2] = x
    twoX = 2 .* x
    for k in 2:n
        T[:, k+1] = twoX .* T[:, k] .- T[:, k-1]
    end
    return T
end

# ---------------------------------------------------------------- diskfun ---
"""
    g = diskfun(f::BallFun)
    g = diskfun(f, "x", c), diskfun(f, "y", c), diskfun(f, "z", c)
    g = diskfun(f, phi, theta, psi, c)

Slice of a BALLFUN on a plane (port of @ballfun/diskfun.m).

`diskfun(f)` is the slice of f in the equatorial plane z = 0 (a DISKFUN).
`diskfun(f, "x", c)` (resp. "y", "z") is the slice of f on the plane x = c
(resp. y = c, z = c), scaled to the unit disk.  `diskfun(f, phi, theta, psi)`
rotates f with the Euler angles (phi, theta, psi) (see `rotate`) before
taking the slice z = c.
"""
function diskfun(f::BallFun, varargin...)
    if isempty(f)
        return diskfun()
    end

    phi, theta, psi, c = _ballfun_diskfun_parseInputs(varargin...)

    if abs(c) > 1
        cheb_error("CHEBFUN:BALLFUN:diskfun:sliceNotInBall",
                   "The specified slice does not lie in unit ball.")
    end

    # Rotate f
    f = rotate(f, phi, theta, psi)
    m, n, _ = size(f)

    # m must be odd and n even
    m = m + 1 - mod(m, 2)
    n = n + mod(n, 2)

    # Evaluation points
    rho = chebpts(m) .* sqrt(1 - c^2)
    rho = rho[cld(m, 2):end]
    lambda = pi .* trigpts(n)
    r = sqrt.(rho .^ 2 .+ c^2)
    theta = atan.(rho, c)

    # Evaluate f at the slice
    G = zeros(eltype(f.coeffs) <: Complex ? ComplexF64 : Float64, length(r), n)
    for i in eachindex(r)
        G[i, :] = vec(fevalm(f, r[i], lambda, theta[i]))
    end
    return diskfun(real.(G))
end

function _ballfun_diskfun_parseInputs(varargin...)
    nargin = length(varargin)
    c = 0
    if nargin == 0
        phi = 0
        theta = 0
        psi = 0
    elseif varargin[1] isa AbstractString || varargin[1] isa Symbol
        phi = 0
        s = String(varargin[1])
        theta = 0
        psi = 0
        if s == "x"
            theta = -pi / 2
            psi = pi / 2
        elseif s == "y"
            theta = -pi / 2
            psi = 0
        elseif s == "z"
            theta = 0
            psi = 0
        end
        if nargin >= 2
            c = varargin[2]
        end
    else
        phi = varargin[1]
        theta = 0
        psi = 0
        if nargin >= 2
            theta = varargin[2]
        end
        if nargin >= 3
            psi = varargin[3]
        end
        if nargin >= 4
            c = varargin[4]
        end
    end
    return phi, theta, psi, c
end

# -------------------------------------------------------------- spherefun ---
"""
    g = spherefun(f::BallFun)
    g = spherefun(f::BallFun, r)

Restriction of a BALLFUN to a sphere (port of @ballfun/spherefun.m):
`spherefun(f, r)` is the SPHEREFUN f(r, lambda, theta) on the sphere of
radius r (default r = 1), scaled to the unit sphere.
"""
function spherefun(f::BallFun, r = 1)
    if isempty(f)
        return spherefun()
    end
    F = f.coeffs
    _, n, p = size(f)

    # Evaluate the coefficients at r
    G = zeros(eltype(F), 1, n, p)
    for i in 1:p
        G[:, :, i] = _ballfun_clenshaw_vec([Float64(r)], F[:, :, i])
    end
    G = reshape(G, n, p)
    return spherefun_coeffs2spherefun(permutedims(G))
end

# ------------------------------------------------------ projectOntoBMCIII ---
"""
    g = projectOntoBMCIII(f)

Projection of a BALLFUN onto the space of functions satisfying the BMC-III
(ball-Fourier-Fourier) symmetry conditions in (r, theta) (port of
@ballfun/projectOntoBMCIII.m).
"""
function projectOntoBMCIII(f::BallFun)
    if isempty(f)
        return f
    end
    F = f.coeffs
    F = permutedims(F, (1, 3, 2))
    F = Array{eltype(F)}(F)
    for l in 1:size(F, 3)
        F[:, :, l] = _ballfun_projectOntoRTheta(F[:, :, l])
    end
    F = permutedims(F, (1, 3, 2))
    return ballfun(F, "coeffs")
end

function _ballfun_projectOntoRTheta(X::AbstractMatrix)
    X = copy(X)
    m, n = size(X)
    zeroMode = n ÷ 2 + 1
    evenModes = [reverse(collect(zeroMode-2:-2:1)); collect(zeroMode+2:2:n)]  # Not including the zero mode
    oddModes = [reverse(collect(zeroMode-1:-2:1)); collect(zeroMode+1:2:n)]

    I = Matrix{Float64}(LinearAlgebra.I, m, m)
    A = I[2:2:end, :]
    C = _ballfun_basicsolve(A, A * X[:, zeroMode])
    C = I \ C
    X[:, zeroMode] = X[:, zeroMode] - C

    A = reshape(real.([(-ComplexF64(im))^k for k in 0:m-1]), 1, m)   # A * X should be the zero vector.
    C = _ballfun_basicsolve(A, A * X[:, evenModes])
    C = I \ C
    X[:, evenModes] = X[:, evenModes] - C

    A = I[1:2:end, :]
    C = _ballfun_basicsolve(A, A * X[:, oddModes])
    C = I \ C
    X[:, oddModes] = X[:, oddModes] - C
    return X
end

# MATLAB A \ B for an underdetermined A whose rows are scaled rows of the
# identity or a single row: the basic solution of the column-pivoted QR (the
# nonzero unknowns are those of the pivot columns, the first columns of
# largest norm).
function _ballfun_basicsolve(A::AbstractMatrix, B::AbstractVecOrMat)
    k, m = size(A)
    T = promote_type(eltype(A), eltype(B))
    Bm = B isa AbstractVector ? reshape(B, :, 1) : B
    Xs = zeros(T, m, size(Bm, 2))
    if k == 1
        j = argmax(abs.(vec(A)))
        Xs[j, :] = Bm[1, :] ./ A[1, j]
    else
        for i in 1:k
            j = findfirst(!iszero, A[i, :])
            j === nothing && continue
            Xs[j, :] = Bm[i, :] ./ A[i, j]
        end
    end
    return B isa AbstractVector ? vec(Xs) : Xs
end

# -------------------------------------------------------------------- scan ---
"""
    scan(f::BallFun)

Not supported for ballfuns (port of @ballfun/scan.m).
"""
scan(f::BallFun, varargin...) =
    cheb_error("CHEBFUN:BALLFUN:SLICE:fail", "Scan is not supported for ballfuns.")
