# Ports of the @spherefun solvers and special functions: poisson, helmholtz,
# gaussfilt, sphharm, rotate, fastSphereEval, roots, and the top-level
# randnfunsphere.

# ----------------------------------------------------------------- poisson ---
"""
    u = spherefun_poisson(f, c, m, n = m)

Fast Poisson solver on the sphere (port of the static
@spherefun/poisson.m): solves `laplacian(u) = f` on the unit sphere with
`mean2(u) = c` (the mean of the right-hand side is subtracted if it is not
zero, with a warning), using an m x n discretization in coefficient space
(m in the latitude, n in the longitude direction).  `f` is a SPHEREFUN, a
function of (lambda, theta), or a matrix of 2D Fourier coefficients.

Algorithm: the Laplacian, multiplied by sin(theta)^2, decouples in the
longitudinal Fourier modes; each mode is a banded linear system in the
Fourier coefficients in theta (the zeroth mode is constrained by the
integral condition).
"""
Base.@nospecializeinfer function spherefun_poisson(@nospecialize(f), c, m, n = m)
    m = Int(m)
    n = Int(n)

    # Construct useful spectral matrices:
    DF1m = trigspec_diffmat(m, 1, 1)
    DF2m = trigspec_diffmat(m, 2)
    DF2n = trigspec_diffmat(n, 2)

    # Multiplication for sin(theta).*cos(theta):
    cfs = trigtech(x -> sin(pi * x) * cos(pi * x))
    Mcossin = trigspec_multmat(m, cfs.coeffs)

    # Multiplication for sin(theta)^2:
    cfs = trigtech(x -> sin(pi * x)^2)
    Msin2 = trigspec_multmat(m, cfs.coeffs)

    Im = sparse(1.0I, m, m)
    scl = diag(DF2n)

    # There is a factor of 4 in the definition of the Fourier coefficients of
    # TRIGTECH vs. the ones used here, which is absorbed below.
    lam0 = trigpts(n, [-pi, pi])
    th0 = trigpts(m, [-pi, pi])

    # Compute the Fourier coefficients of the right-hand side:
    local F, tol
    if f isa SphereFun
        tol = 1e5 * vscale(f) * chebfunpref().cheb2Prefs.chebfun2eps
        F = coeffs2(f, n, m)
    elseif f isa Union{Number,AbstractArray{<:Number}}
        tol = 1e5 * chebfunpref().cheb2Prefs.chebfun2eps
        F = _sa_asmat(f)       # Get trigcoeffs2 of rhs.
    elseif f isa Function
        rhs_lam, rhs_theta = _sa_meshgrid(lam0, th0)
        F = _sa_evalarrays(f, rhs_lam, rhs_theta)
        tol = 1e5 * maximum(abs, F) * chebfunpref().cheb2Prefs.chebfun2eps
        F = vals2coeffs(TrigTech, F)
        F = permutedims(vals2coeffs(TrigTech, permutedims(F)))
    end
    spectral = (; Im, Msin2, DF2m, Mcossin, DF1m, scl)
    return _spherefun_poisson_solve(Matrix{ComplexF64}(F), tol, c, m, n, spectral)
end

@noinline function _spherefun_poisson_solve(F, tol, c, m, n, spectral)
    (; Im, Msin2, DF2m, Mcossin, DF1m, scl) = spectral
    # First, let's deal with the zero mode in lambda: the integral of the
    # right-hand side must be zero.
    k = div(n, 2) + 1
    floorm = div(m, 2)
    mm = collect(-floorm:cld(m, 2)-1)
    en = (2 * pi) .* (1 .+ exp.(im .* pi .* mm)) ./ (1 .- mm .^ 2)
    en[[floorm, floorm + 2]] .= 0
    ii = collect(1:m)
    meanF = transpose(en[ii]) * F[ii, k] / en[div(m, 2)+1]
    if abs(meanF) > tol
        cheb_warn("CHEBFUN:SPHEREFUN:POISSON:meanRHS",
                  "The integral of the right hand side may not be zero, which is " *
                  "required for there to exist a solution to the Poisson " *
                  "equation. Subtracting the mean off the right hand side now.")
    end
    F[div(m, 2)+1, k] = F[div(m, 2)+1, k] - meanF

    # Multiply the right-hand side by sin(theta)^2:
    F = Msin2 * F

    # Solution will be stored in matrix CFS:
    CFS = zeros(ComplexF64, m, n)

    # Laplacian in theta (multiplied by sin(theta)^2):
    L = Msin2 * DF2m + Mcossin * DF1m

    # Solve for the nonzero modes:
    kk = [collect(div(n, 2):-1:1); collect(div(n, 2)+2:n)]
    for k in kk
        CFS[:, k] = (L + scl[k] * Im) \ F[:, k]
    end

    # Now solve for the zeroth mode, imposing the integral condition:
    k = div(n, 2) + 1
    ii = [collect(1:floorm); collect(floorm+2:m)]
    CFS[:, k] = vcat(sparse(transpose(en)), L[ii, :]) \ [0; F[ii, k]]

    # Convert to a SPHEREFUN and add the constant:
    return plus(spherefun_coeffs2spherefun(CFS), c)
end

# --------------------------------------------------------------- helmholtz ---
"""
    u = spherefun_helmholtz(f, K, m, n = m)

Helmholtz solver on the sphere (port of the static @spherefun/helmholtz.m):
solves `laplacian(u) + K^2 u = f` on the unit sphere with an m x n
discretization (m in latitude, n in longitude).  `f` is a SPHEREFUN or a
function of (lambda, theta).  If K = sqrt(l(l+1)) for an integer l the
solution is not unique and an error is thrown.
"""
Base.@nospecializeinfer function spherefun_helmholtz(@nospecialize(f), K, m, n = m)
    c = 1  # Coefficient of the Laplacian.

    # If K = 0, then use the Poisson solver:
    if K == 0
        return spherefun_poisson(f, 0, m, n)
    end

    # Is K = sqrt(l*(l+1)), where l is an integer?  Then there are infinitely
    # many solutions.
    e = eigvals(_spherefun_eigmat(K))
    e = e[real.(e) .> 0]
    e = e[abs.(e .- mround.(e)) .< 1e-13]
    if !isempty(e)
        cheb_error("SPHEREFUN:HELMHOLTZ:EIGENVALUE",
                   "There are infinitely many solutions since K is an eigenvalue of the Helmholtz operator.")
    end

    if (m <= 0) || (n <= 0)
        cheb_error("CHEBFUN:SPHEREFUN:HELMHOLTZ:badInput",
                   "Discretization sizes should be positive numbers")
    end

    if (m == 1) && (n == 1)
        # This is the only mode, i.e., the constant.
        f = spherefun(f)
        return plus(mean2(f) / K^2, mtimes(0, f))
    end
    m = Int(m)
    n = Int(n)

    # Make m even so that the pole is a grid point.
    m = m + mod(m, 2)

    # Construct useful spectral matrices:
    Im = sparse(1.0I, m, m)
    DF1m = trigspec_diffmat(m, 1, 1)
    DF2m = trigspec_diffmat(m, 2)
    DF2n = trigspec_diffmat(n, 2)

    # Multiplication for sin(theta).*cos(theta):
    cfs = trigtech(x -> sin(pi * x) * cos(pi * x))
    Mcossin = trigspec_multmat(m, cfs.coeffs)

    # Multiplication for sin(theta)^2:
    cfs = trigtech(x -> sin(pi * x)^2)
    Msin2 = trigspec_multmat(m, cfs.coeffs)

    # Discretization points:
    lam0 = linspace(-pi, pi, n + 1)[1:end-1]
    th0 = linspace(-pi, pi, m + 1)[1:end-1]

    # Compute the Fourier coefficients of the right-hand side:
    local F
    if f isa SphereFun
        F = coeffs2(f, n, m)
    elseif f isa Function
        rhs_lam, rhs_th = _sa_meshgrid(lam0, th0)
        F = _sa_evalarrays(f, rhs_lam, rhs_th)      # Get (trigvals,trigvals) of rhs
        F = vals2coeffs(TrigTech, F)                # Get in Fourier basis
        F = permutedims(vals2coeffs(TrigTech, permutedims(F)))
    end
    spectral = (; Im, Msin2, DF2m, Mcossin, DF1m, DF2n)
    return _spherefun_helmholtz_solve(Matrix{ComplexF64}(F), K, c, m, n, spectral)
end

@noinline function _spherefun_helmholtz_solve(F, K, c, m, n, spectral)
    (; Im, Msin2, DF2m, Mcossin, DF1m, DF2n) = spectral
    # The integral constraint for the zero mode:
    k = div(n, 2) + 1
    floorm = div(m, 2)
    mm = collect(-floorm:cld(m, 2)-1)
    en = (2 * pi) .* (1 .+ exp.(im .* pi .* mm)) ./ (1 .- mm .^ 2)
    en[[floorm, floorm + 2]] .= 0
    int_const = transpose(en) * F[:, k] / K^2

    # Multiply the right-hand side by sin(theta)^2:
    F = Msin2 * F / K^2

    # Solution will be stored in matrix CFS:
    CFS = zeros(ComplexF64, m, n)

    # Helmholtz operator in theta (multiplied by sin(theta)^2):
    L = c * (Msin2 * DF2m + Mcossin * DF1m) / K^2 + Msin2
    scl = c * diag(DF2n) / K^2

    # Solve for the nonzero modes:
    for k in [collect(div(n, 2):-1:1); collect(div(n, 2)+2:n)]
        CFS[:, k] = (L + scl[k] * Im) \ F[:, k]
    end

    # Now solve for the zeroth mode, imposing the integral condition:
    k = div(n, 2) + 1
    ii = [collect(1:floorm); collect(floorm+2:m)]
    CFS[:, k] = vcat(sparse(transpose(en)), L[ii, :]) \ [int_const; F[ii, k]]

    # Convert to a SPHEREFUN:
    return spherefun_coeffs2spherefun(CFS)
end

# MATLAB [ -1 K^2 ; 1 0 ] (complex if K is complex).
_spherefun_eigmat(K::Real) = [-1.0 Float64(K)^2; 1.0 0.0]
_spherefun_eigmat(K::Complex) = ComplexF64[-1 K^2; 1 0]

"""
    g = gaussfilt(f, sig = pi/180)

Gaussian filtering of a SPHEREFUN (port of @spherefun/gaussfilt.m): the
solution at time t = sig^2/2 of the heat equation on the sphere with initial
condition f, computed with one implicit (backward Euler) step, i.e., the
Helmholtz equation laplacian(g) - (1/dt) g = -(1/dt) f.
"""
function gaussfilt(f::SphereFun, sig = pi / 180)
    dt = 0.5 * sig^2
    n, m = length(f; nargout = 2)
    K = sqrt(1 / dt) * im
    return spherefun_helmholtz(mtimes(-1 / dt, f), K, m, n)
end

# ----------------------------------------------------------------- sphharm ---
"""
    Y = spherefun_sphharm(l, m)

The real-valued spherical harmonic of degree l and order m (|m| <= l),
normalized to have unit L2 norm on the sphere, as a SPHEREFUN (port of the
static @spherefun/sphharm.m).  Positive orders give cos(m*lambda), negative
ones sin(|m|*lambda) dependence; the Condon-Shortley phase is included.
"""
function spherefun_sphharm(l, m)
    if l < abs(m)
        cheb_error("CHEBFUN:SPHEREFUN:sphHarm", "Degree must be >= order for spherical harmonic ")
    end
    coord = 0
    if coord == 1
        dom = [-pi, pi, -pi / 2, pi / 2]
    else
        dom = [-pi, pi, 0.0, pi]
    end
    # Sample on a grid that exactly recovers the harmonic:
    ll = trigpts(2 * abs(m) + 2, dom[1:2])
    tt = linspace(dom[3], dom[4], 2 * l + 2)
    return spherefun(_spherefun_mySphHarm(l, m, ll, tt), dom)
end

# Compute the (normalized) spherical harmonic of degree l_max and order m_max
# on the tensor grid lam x th (by the three-term recurrence in the degree).
function _spherefun_mySphHarm(l_max, m_max, lam, th)
    abs_m_max = abs(m_max)
    lam = reshape(collect(lam), 1, :)
    th = vec(collect(th))
    p = length(th)
    CosTh = cos.(th)

    # Normalized associated Legendre functions: start with P_{m}^{m}/sin^m:
    Pold = ones(p)
    for m in 1:abs_m_max
        Pold = sqrt((2 * m + 1) / (2 * m - (m == 1))) .* Pold
    end
    Poldold = zeros(p)

    # Recurrence in the degree:
    for l in abs_m_max+1:l_max
        anm = sqrt((4 * l^2 - 1) / ((l - abs_m_max) * (l + abs_m_max)))
        bnm = sqrt((2 * l + 1) * (l + abs_m_max - 1) * (l - abs_m_max - 1) /
                   ((l - abs_m_max) * (l + abs_m_max) * (2 * l - 3)))
        Pl = anm .* CosTh .* Pold .- bnm .* Poldold
        Poldold = Pold
        Pold = Pl
    end

    # Normalize and multiply by sin^m:
    Pold = (-1)^abs_m_max .* mpower.(sin.(th), abs_m_max) .* Pold ./ sqrt(4 * pi)

    # Multiply by the longitude dependence:
    pos = abs(max(0, sign(m_max + 1)))
    return reshape(Pold, :, 1) * (pos .* cos.(m_max .* lam) .+ (1 - pos) .* sin.(abs(m_max) .* lam))
end

# ------------------------------------------------------------------ rotate ---
"""
    g = rotate(f, phi, theta, psi, method = "nufft")

Rotate a SPHEREFUN by the Euler angles phi, theta, psi (ZXZ convention):
`g(x) = f(R x)` with R = B*C*D, D a rotation by phi about z, C by theta
about x, B by psi about z (port of @spherefun/rotate.m).  The rotated
function is sampled on a grid that recovers it exactly, using a 2D
nonuniform FFT ("nufft", default) or direct evaluation ("feval").
"""
function rotate(f::SphereFun, phi = nothing, theta = 0, psi = 0, method = "nufft")
    if phi === nothing
        return f
    end

    m, n = length(f; nargout = 2)

    n = max(m, n)             # Using this sampling we should exactly recover the rotated f.
    m = n + mod(n, 2)         # Number of columns must be even.
    n = cld(n, 2) + 2

    # Sample grid (the poles are sampled once):
    lam, th = _sa_meshgrid(trigpts(m, [-pi, pi]), linspace(0, pi, n))
    lam[1, :] .= 0
    lam[n, :] .= 0

    # Cartesian coordinates of the grid points:
    x = cos.(lam) .* sin.(th)
    y = sin.(lam) .* sin.(th)
    z = cos.(th)

    # Rotation matrix:
    D = [cos(phi) sin(phi) 0; -sin(phi) cos(phi) 0; 0 0 1]
    C = [1 0 0; 0 cos(theta) sin(theta); 0 -sin(theta) cos(theta)]
    B = [cos(psi) sin(psi) 0; -sin(psi) cos(psi) 0; 0 0 1]
    R = B * C * D

    # Rotated points:
    u = R[1, 1] .* x .+ R[1, 2] .* y .+ R[1, 3] .* z
    v = R[2, 1] .* x .+ R[2, 2] .* y .+ R[2, 3] .* z
    w = R[3, 1] .* x .+ R[3, 2] .* y .+ R[3, 3] .* z

    # Spherical coordinates of the rotated points:
    lam, th, _ = _spherefun_cart2sph(u, v, w)
    th = pi / 2 .- th   # Adjust elevation angle since matlab uses latitude.

    if _sa_streq(method, "nufft")     # NUFFT evaluation using 2D NUFFT
        g = real(fastSphereEval(f, lam, th))
        f = spherefun(g)
    elseif _sa_streq(method, "feval") # FEVAL evaluation using Horner
        g = feval(f, lam, th)
        f = spherefun(g)
    else
        cheb_error("CHEBFUN:SPHEREFUN:rotate:method", "Unrecognized algorithm.")
    end
    return simplify(f)
end

# ---------------------------------------------------------- fastSphereEval ---
"""
    vals = fastSphereEval(f, lambda, theta)

Evaluate a SPHEREFUN at the points (lambda, theta) by a 2D nonuniform FFT
(port of @spherefun/fastSphereEval.m; Ruiz-Antolin & Townsend's NUFFT based
on low rank approximation of the nonuniform-to-uniform kernel).
"""
function fastSphereEval(f::SphereFun, lambda, theta)
    # Desired tolerance:
    tol = 10 * eps()

    # Scale to [0, 1] (and flip for the sign of the exponent):
    lambda = -lambda ./ (2 * pi)
    theta = -theta ./ (2 * pi)
    M, N = size(lambda)

    n, m = length(f; nargout = 2)
    # Make sure the number of coefficients is odd:
    m = m + (1 - mod(m, 2))
    n = n + (1 - mod(n, 2))

    # Get the low rank coefficients:
    C, D, R = coeffs2(f, n, m; nargout = 3)
    rk = size(D, 1)

    lambda = vec(lambda)
    theta = vec(theta)

    # Nearest points on the equispaced grid:
    xj = mround.(n .* lambda) ./ n
    xt = mod.(mround.(Int, n .* lambda), n) .+ 1
    yj = mround.(m .* theta) ./ m
    yt = mod.(mround.(Int, m .* theta), m) .+ 1

    mm = collect(-div(m, 2):div(m, 2))
    nn = collect(-div(n, 2):div(n, 2))

    # Low rank approximation of the kernel in the theta direction:
    er = m .* (theta .- yj)
    gam = norm(er, Inf)
    xi = log(log(10 / tol) / gam / 7)
    lw = xi - log(xi) + log(xi) / xi + 0.5 * log(xi)^2 / xi^2 - log(xi) / xi^2
    K1 = Int(ceil(5 * gam * exp(lw)))
    Dy = Diagonal(im .^ (0:K1-1))
    invDy = Diagonal((1 / im) .^ (0:K1-1))
    U1 = real(_spherefun_chebT(K1 - 1, er ./ gam) * _spherefun_besselCoeffs(K1, gam) * Dy)
    V1 = _spherefun_chebT(K1 - 1, 2 .* mm ./ m) * invDy

    # Low rank approximation of the kernel in the lambda direction:
    er = n .* (lambda .- xj)
    gam = norm(er, Inf)
    xi = log(log(10 / tol) / gam / 7)
    lw = xi - log(xi) + log(xi) / xi + 0.5 * log(xi)^2 / xi^2 - log(xi) / xi^2
    K2 = Int(ceil(5 * gam * exp(lw)))
    Dx = Diagonal(im .^ (0:K2-1))
    invDx = Diagonal((1 / im) .^ (0:K2-1))
    U2 = real(_spherefun_chebT(K2 - 1, er ./ gam) * _spherefun_besselCoeffs(K2, gam) * Dx)
    V2 = _spherefun_chebT(K2 - 1, 2 .* nn ./ n) * invDx

    # FFTs of the columns and rows:
    FFT_cols = zeros(m, rk, K1)
    for s in 1:K1
        CV1 = C .* V1[:, s]
        FFT_cols[:, :, s] = real(mfft(ifftshift(CV1, 1)))
    end

    FFT_rows = zeros(rk, n, K2)
    for r in 1:K2
        RV2 = transpose(R .* V2[:, r])
        FFT_rows[:, :, r] = real(D * mfft(ifftshift(RV2, 2), nothing, 2))
    end

    # Permute to make the evaluation fast:
    XX = permutedims(FFT_rows, (1, 3, 2))
    YY = permutedims(FFT_cols, (3, 2, 1))
    X = [XX[:, :, k] for k in 1:n]
    Y = [YY[:, :, k] for k in 1:m]

    # Find the unique grid points that are nearest to the evaluation points:
    ii = yt
    jj = xt
    c, ic = _spherefun_uniquerows(hcat(ii, jj))
    Y = Y[c[:, 1]]
    X = X[c[:, 2]]
    idic = sortperm(ic; alg = MergeSort)
    srt_ic = ic[idic]
    breaks = findall(diff(srt_ic) .!= 0)
    push!(breaks, length(idic))   # Include the endpoint

    cnt = 1
    ov = ones(K2)
    vals = zeros(M, N)   # Allocate storage for output.
    for idx in 1:size(c, 1)
        kk = idic[cnt:breaks[idx]]
        A = U1[kk, :] * Y[idx]
        vals[kk] = (U2[kk, :] .* (A * X[idx])) * ov  # This is faster than sum2
        cnt = breaks[idx] + 1
    end
    return vals
end

# MATLAB [c, ~, ic] = unique(A, 'rows') for an integer matrix A.
function _spherefun_uniquerows(A::AbstractMatrix)
    rowsA = [Tuple(A[i, :]) for i in 1:size(A, 1)]
    urows = sort(unique(rowsA))
    pos = Dict(r => k for (k, r) in enumerate(urows))
    c = isempty(urows) ? zeros(Int, 0, size(A, 2)) :
        permutedims(reduce(hcat, [collect(r) for r in urows]))
    ic = [pos[r] for r in rowsA]
    return c, ic
end

# Coefficients of the Chebyshev-Bessel expansion of the NUFFT kernel.
function _spherefun_besselCoeffs(K, gam)
    arg = -gam * pi / 2
    cfs = zeros(ComplexF64, K, K)
    for qq in 0:K-1, pp in 0:K-1
        # Only the entries with pp + qq even are nonzero (integer orders):
        if iseven(pp + qq)
            cfs[pp+1, qq+1] = 4 * im^qq * besselj((pp + qq) ÷ 2, arg) * besselj((qq - pp) ÷ 2, arg)
        end
    end
    cfs[1, :] = cfs[1, :] ./ 2
    cfs[:, 1] = cfs[:, 1] ./ 2
    return cfs
end

# Chebyshev polynomials T_0, ..., T_n evaluated at the column x.
function _spherefun_chebT(n, x)
    x = vec(x)
    N = length(x)
    T = zeros(N, n + 1)
    T[:, 1] .= 1
    if n == 1
        # (MATLAB returns here, before setting T(:,2).)
        return T
    end
    n >= 1 && (T[:, 2] = x)
    twoX = 2 .* x
    for k in 2:n
        T[:, k+1] = twoX .* T[:, k] .- T[:, k-1]
    end
    return T
end

# ------------------------------------------------------------------- roots ---
"""
    r = roots(f::SphereFun)

Zero contours of a SPHEREFUN (port of @spherefun/roots.m): a vector of
CHEBFUNs (one per contour) with three columns, the (x, y, z) coordinates of
the contour on the sphere.  The contours are computed with the CHEBFUN2
ROOTS of the function on a slightly extended domain in spherical coordinates.
"""
function roots(f::SphereFun; nargout::Int = 1)
    if isempty(f)
        return Float64[]
    end

    rts = roots(chebfun2(f, [-pi - 2 * pi / 100, pi, 0, pi]))

    if rts isa AbstractArray && isempty(rts)
        return Any[]
    end

    x = chebpts(max(length(rts), 17) + 1)
    vals = feval_mat(rts, x)
    r = Any[]
    for k in 1:size(vals, 2)
        comp = feval_mat(extractColumns(rts, k), x)[:, 1]
        lam = real(comp)
        th = imag(comp)

        idlam = (lam .<= pi) .& (lam .>= -pi)
        idth = (th .<= pi) .& (th .>= 0)
        id = idlam .& idth
        if any(id)
            AX = cos.(lam) .* sin.(th)
            AY = sin.(lam) .* sin.(th)
            AZ = cos.(th)
            if norm(abs.(AZ) .- 1, Inf) > 1e4 * eps()
                push!(r, chebfun([AX AY AZ]))
            end
        end
    end
    return r
end

# ---------------------------------------------------------- randnfunsphere ---
"""
    f = randnfunsphere(lambda = 1)
    f = randnfunsphere(lambda, "monochrome")

Smooth random function on the unit sphere (port of randnfunsphere.m): a
SPHEREFUN of maximum wavelength of about 2pi/LAMBDA and standard normal
distribution N(0,1) at each point, obtained from a combination of spherical
harmonics with random coefficients.  With "monochrome" (or just "m"), a
fixed-degree expansion is used so that all components have wave number
about equal to 2pi/LAMBDA.  `randnfunsphere("m")` uses lambda = 1.
"""
function randnfunsphere(lambda = nothing, type = nothing)
    # Parse the inputs
    if lambda === nothing
        lambda = 1
        type = "white"
    elseif type === nothing
        # User either called randnfunsphere(lambda) or randnfunsphere('monochromatic')
        if lambda isa Number
            type = "white"
        elseif _sa_isstr(lambda) && startswith(lowercase(String(lambda)), "m")
            lambda = 1
            type = "monochromatic"
        else
            cheb_error("CHEBFUN:SPHEREFUN:randnspherefun:inputUnknown",
                       "Input argument unknown, options are a positive number or the string 'monochromatic'.")
        end
    else
        if !(lambda isa Number)
            cheb_error("CHEBFUN:SPHEREFUN:randnspherefun:inputUnknown",
                       "First input argument must be a positive number.")
        end
        if !_sa_isstr(type) || !startswith(lowercase(String(type)), "m")
            cheb_error("CHEBFUN:SPHEREFUN:randnspherefun:inputUnknown",
                       "Second input argument unknown.  The only option is 'monochromatic'.")
        else
            type = "monochromatic"
        end
    end

    # Since the unit sphere has circumference L = 2*pi, the following
    # choice matches the choice deg = floor(L/lambda) in randnfun.
    deg = floor(Int, 2 * pi / lambda)

    # We do not use adaptive construction, but just sample the function on a
    # fine enough grid to exactly resolve it then pass this to the constructor.

    # Sampling grid to exactly recover the random spherical harmonic:
    ll = trigpts(2 * deg + 2, [-pi, pi])
    tt = linspace(0, pi, 2 * deg + 2)

    if type == "monochromatic"
        c = randn(2 * deg + 1)
        c = sqrt(4 * pi / count(!=(0), c)) .* c     # normalize so variance is 1
        f = spherefun(_spherefun_sphHarmSumFixedDeg(ll, tt, deg, c))
    else
        c = randn((deg + 1)^2)
        c = sqrt(4 * pi / count(!=(0), c)) .* c     # normalize so variance is 1
        f = spherefun(_spherefun_sphHarmSum(ll, tt, deg, c))
    end

    # Simplify the result
    return simplify(f)
end

# Linear combination of all spherical harmonics up to degree DEG over the
# tensor product grid LAM x TH; COEFFS has (DEG+1)^2 entries ordered by degree
# and order (e.g., for degree 3: 0,-1,0,1,-2,-1,0,1,2,-3,-2,-1,0,1,2,3).
function _spherefun_sphHarmSum(lam, th, deg, coeffs)
    # Legendre operates on cos(th):
    costh = cos.(vec(th))
    lam = vec(lam)

    # Handle the zero degree term separately since it's simple
    c = coeffs[1]
    coeffs = coeffs[2:end]
    F = fill(1 / sqrt(4 * pi) * c, length(costh), length(lam))

    for l in 1:deg
        # Normalization terms for the associated Legendre functions.
        m = collect(0:l)
        a = (-1.0) .^ m ./ sqrt.((1 .+ Float64.(m .== 0)) .* pi)

        # Compute the associated Legendre functions of cos(th) (Co-latitude)
        G = _spherefun_legendre_norm(l, costh)

        # Extract out the coefficients and then discard the coefficients from
        # the global coeffs vector.
        c = coeffs[1:(2*l+1)]
        coeffs = coeffs[(2*l+1)+1:end]

        # Multiply the random coefficients by the associated Legendre
        # polynomials (positive (including zero) and negative orders).
        Gp = (a .* c[l+1:end]) .* G                    # (l+1) x p
        Gn = (a[2:end] .* c[l:-1:1]) .* G[2:end, :]    # l x p

        # Multiply by the correct Fourier modes in the longitude variable and
        # sum up the results.
        F = F .+ transpose(Gp) * cos.(collect(0:l) * transpose(lam)) .+
            transpose(Gn) * sin.(collect(1:l) * transpose(lam))
    end
    return F
end

# Linear combination of all spherical harmonics of the fixed degree L over
# the tensor product grid LAM x TH; C has 2L+1 entries (orders -L, ..., L).
function _spherefun_sphHarmSumFixedDeg(lam, th, l, c)
    costh = cos.(vec(th))
    lam = vec(lam)

    # Normalization terms for the associated Legendre functions.
    m = collect(0:l)
    a = (-1.0) .^ m ./ sqrt.((1 .+ Float64.(m .== 0)) .* pi)

    # Compute the associated Legendre functions of cos(th) (Co-latitude)
    F = _spherefun_legendre_norm(l, costh)

    Fp = (a .* c[l+1:end]) .* F
    Fn = (a[2:end] .* c[l:-1:1]) .* F[2:end, :]

    return transpose(Fp) * cos.(collect(0:l) * transpose(lam)) .+
           transpose(Fn) * sin.(collect(1:l) * transpose(lam))
end

"""
    P = _spherefun_legendre_norm(n, x)

MATLAB's `legendre(n, x, 'norm')` (clean-room): the fully normalized
associated Legendre functions of degree n and orders m = 0, ..., n at the
points x (an (n+1) x length(x) matrix), normalized so that the integral of
the square over [-1, 1] is 1, without the Condon-Shortley phase.  Computed
by the standard stable recurrences for normalized functions:
P_0^0 = 1/sqrt(2), P_m^m = sqrt((2m+1)/(2m)) sqrt(1-x^2) P_{m-1}^{m-1},
P_{m+1}^m = sqrt(2m+3) x P_m^m and the three-term recurrence in the degree.
"""
function _spherefun_legendre_norm(n::Integer, x::AbstractVector)
    x = Float64.(x)
    p = length(x)
    s = sqrt.(1 .- x .^ 2)
    P = zeros(n + 1, p)
    Pmm = fill(1 / sqrt(2), p)
    for m in 0:n
        if m > 0
            Pmm = sqrt((2 * m + 1) / (2 * m)) .* s .* Pmm
        end
        if m == n
            P[m+1, :] = Pmm
            continue
        end
        # Recurrence in the degree for fixed order m:
        Pold = Pmm
        Pl = sqrt(2 * m + 3) .* x .* Pmm
        if m + 1 == n
            P[m+1, :] = Pl
            continue
        end
        Poldold = Pold
        Pold = Pl
        for l in m+2:n
            anm = sqrt((4 * l^2 - 1) / ((l - m) * (l + m)))
            bnm = sqrt(((l - 1)^2 - m^2) * (2 * l + 1) / ((l^2 - m^2) * (2 * l - 3)))
            Pl = anm .* x .* Pold .- bnm .* Poldold
            Poldold = Pold
            Pold = Pl
        end
        P[m+1, :] = Pold
    end
    return P
end
