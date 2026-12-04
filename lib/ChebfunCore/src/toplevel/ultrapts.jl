# Port of ultrapts.m (Ultraspherical points and Gauss-Gegenbauer quadrature).

"""
    x = ultrapts(n, lambda)
    x = ultrapts(n, lambda, interval)
    x = ultrapts(n, lambda, method)              (method = "default", "GW", "ASY", "REC")
    x = ultrapts(n, lambda, interval, method)
    x, w, v, t = ultrapts(n, lambda, ...; nargout=4)

Port of ultrapts.m: the `n` ultraspherical points `x` (column Vector) for the
weight function (1-x^2)^(lambda-1/2), lambda > -1/2, the Gauss-Gegenbauer
weights `w` (a MATLAB row vector, returned as a Vector), barycentric weights
`v` (scaled so that max(abs(v)) = 1) and angles `t = acos(x)`.  Outputs
beyond `x` are returned (as a tuple) only when `nargout > 1`.

Methods: REC (recurrence + Newton), ASY (Hale-Townsend / Peixoto
asymptotics) and GW (Golub-Welsch); the default depends on `lambda` and `n`
as in MATLAB.  lambda = 0, 1 (Gauss-Chebyshev) and 1/2 (Gauss-Legendre, via
`legpts`) are treated specially.
"""
function ultrapts(n::Real, lambda::Real, int = nothing, meth = nothing; nargout::Int = 1)
    interval = [-1.0, 1.0]
    method = "default"
    method_set = false
    lambda = Float64(lambda)    # (MATLAB doubles)

    if lambda <= -0.5
        cheb_error("CHEBFUN:ultrapts:sizeLAMBDA", "LAMBDA must be greater than -1/2.")
    elseif lambda >= 30
        cheb_warn("CHEBFUN:ultrapts:largeLAMBDA", "LAMBDA >= 30. Results may not be accurate.")
    end

    if int !== nothing
        if meth !== nothing
            interval = floatvec(int)
            method = String(meth)
            method_set = true
        else
            if int isa AbstractString || int isa Symbol
                method = String(int)
                method_set = true
            else
                interval = floatvec(int)
            end
        end
        validStrings = ("default", "gw", "asy", "rec")
        if !(lowercase(method) in validStrings)
            cheb_error("CHEBFUN:ultrapts:inputs", "Unrecognised input string: " * method)
        end
        if any(isinf, interval) || length(interval) != 2 || interval[1] >= interval[2]
            cheb_error("CHEBFUN:ultrapts:inputs", "Interval invalid.")
        end
    end

    # Special cases:
    if n < 0
        cheb_error("CHEBFUN:ultrapts:n", "First input should be positive number.")
    end
    n = Int(n)
    # The legacy second-kind special case observes the preferred Chebyshev domain.
    points = n > 2 && lambda == 1 ? chebpts(n + 2, 2) : nothing
    return _legpts_out(nargout, _ultrapts_rule(n, lambda, interval, method, method_set, nargout, points)...)
end

function _ultrapts_rule(n::Int, lambda::Float64, interval::Vector, method::String,
                        method_set::Bool, nargout::Int, points::Union{Nothing,Vector} = nothing)
    if n == 0      # Return empty vectors if n == 0
        return Float64[], Float64[], Float64[], Float64[]
    elseif n == 1
        x = [0.0]
        w = [sqrt(pi) * exp(loggamma(lambda + 0.5) - loggamma(lambda + 1))]
        v = [1.0]
        t = [1.0]
        x, w = _ultrapts_rescale(x, w, interval, lambda)
        return x, w, v, t
    elseif n == 2
        x = [-1.0, 1.0] ./ sqrt(2 * (1 + lambda))
        w1 = sqrt(pi) * exp(loggamma(lambda + 0.5) - loggamma(lambda + 1))
        w = [w1, w1] ./ 2
        v = [1.0, -1.0]
        t = acos.(x)
        x, w = _ultrapts_rescale(x, w, interval, lambda)
        return x, w, v, t
    end

    # Special lambda cases:
    if lambda == 0          # Gauss-Chebyshev: lambda = 0
        x = _chebpts_scaleNodes(_chebpts_nodes(ChebTech1, n), (interval[1], interval[2]))
        v = _chebpts_barycentric(ChebTech1, n)
        w = fill(pi / n, n)
        _, w = _ultrapts_rescale(x, w, interval, lambda)
        t = macos(x)     # (x is already scaled: complex if outside [-1, 1], as in MATLAB)
        if interval isa Vector{Float64}
            t isa Vector{Float64} && return x, w, v, t
            return x, w, v, t::Vector{ComplexF64}
        end
        return x, w, v, t
    elseif lambda == 1      # Gauss-Chebyshev2: lambda = 1
        x = points === nothing ? _chebpts_nodes(ChebTech2, n + 2) : points
        x = x[2:n+1]
        w = pi / (n + 1) .* (1 .- x .^ 2)
        t = acos.(x)
        v = (1 .- x .^ 2)
        v[2:2:end] .= -v[2:2:end]
        x, w = _ultrapts_rescale(x, w, interval, lambda)
        return x, w, v, t
    elseif lambda == 0.5    # Gauss-Legendre: lambda = 1/2
        selector = QuadratureOptions(method=Symbol(lowercase(method))).method
        x, w, v, t = _legpts_rule(n, _POINTS_INTERVAL, selector, 4)
        x, w = _ultrapts_rescale(x, w, interval, lambda)
        return x, w, v, t
    end

    return _ultrapts_general_rule(n, lambda, interval, method, method_set, nargout)
end

function _ultrapts_general_rule(n::Int, lambda::Float64, interval::Vector, method::String,
                                method_set::Bool, nargout::Int)
    # Choose the method:
    local x::Vector{Float64}, w::Vector{Float64}, v::Vector{Float64}, t::Vector{Float64}
    t = Float64[]
    nrec = lambda <= 3 ? 100 : lambda <= 8 ? 500 : lambda <= 13 ? 1000 : lambda <= 20 ? 2000 : 3000
    if (n < nrec && !method_set) || lowercase(method) == "rec"
        x, w, v = _ultrapts_rec(n, lambda)       # REC (Recurrence relation) [3]
    elseif lowercase(method) == "gw"
        x, w, v = _ultrapts_gw(n, lambda)        # GW [1]
    else
        x, w, v, t = _ultrapts_asy(n, lambda)    # HT [2] and Peixoto [4]
    end

    # Compute a T is one is asked for:
    if nargout == 4 && isempty(t)
        t = acos.(x)
    end

    # Scale the nodes and quadrature weights:
    x, w = _ultrapts_rescale(x, w, interval, lambda)

    # Normalise the barycentric weights:
    v = abs.(v)
    v[2:2:end] .= -v[2:2:end]
    v = v ./ maximum(abs.(v))
    return x, w, v, t
end

function _ultrapts_rescale(x, w, interval, lambda)
    if !(interval[1] == -1 && interval[2] == 1)
        dab = interval[2] - interval[1]
        x = (x .+ 1) ./ 2 .* dab .+ interval[1]
        w = (0.5 * dab)^(2 * lambda) .* w
    end
    return x, w
end

# -------------------- Golub-Welsch --------------------
function _ultrapts_gw(n, lambda)
    i = collect(1:n-1)
    bb = 0.5 .* sqrt.(i .* (i .+ 2 * lambda .- 1) ./ (i .+ lambda) ./ (i .+ lambda .- 1))
    TT = diagm(1 => bb, -1 => bb)                # Jacobi matrix.
    x, V = eigen(Symmetric(TT))                  # Eigenvalue decomposition.
    x = collect(x)                               # Jacobi points.
    w = V[1, :] .^ 2 .* (2^(2 * lambda) * exp(2 * loggamma(lambda + 0.5) - loggamma(2 * lambda + 1)))
    v = sqrt.(1 .- x .^ 2) .* abs.(V[1, :])      # Barycentric weights.
    return x, w, v
end

# -------------------- Recurrence + Newton --------------------
function _ultrapts_rec(n, lambda)
    lam2 = lambda + lambda

    # Asymptotic formula - only for positive x.
    m = floor(Int, 0.5 * (n + 1))  # Computes only nonnegative x.
    k = collect(1.0:m)
    theta = (k .- (1 - lambda) * 0.5) ./ (n + lambda) .* pi
    x0 = cos.(theta)
    cos2 = x0 .* x0
    x = cos.(theta .+ lambda * (1 - lambda) / (2 * (n + lambda)^2) .* (1 .- (6 .+ lambda *
            (1 - lambda) .* (9 .- 2 .* cos2)) ./ (12 * (n + lambda)^2 .*
            (1 .- cos2))) .* cot.(theta))

    # Initial guesses near the boundary:
    if lambda > 0 && lambda < 1
        if mtrue(x .> x0)
            x = x0
        end
    elseif n > 21
        Lam = lambda * (1 - lambda)
        N = sqrt((n + lambda)^2 + lambda * (1 - lambda) / 3)
        bz = besselroots(lambda - 0.5, 10)   # Approximates zeros of Bessel.
        x[1:10] = cos.(bz ./ N .- Lam / 90 .* (bz .^ 3 .+ 2 * (lambda^2 - lambda - 0.75) .* bz) ./ N^5)
    end

    # Newton iteration:
    dx = [Inf]
    counter = 0
    r1 = zeros(n)
    r2 = zeros(n)
    for k in 1:n
        r1[k] = 2 * (k - 1 + lambda) / k
        r2[k] = (k - 2 + lam2) / k
    end
    while norm(dx, Inf) > eps() && counter < 20
        P = ones(length(x))
        P1 = zeros(length(x))
        counter = counter + 1
        for k in 1:n
            P2 = P1
            P1 = P
            P = r1[k] .* x .* P1 .- r2[k] .* P2   # P(x) is the orthogonal polynomial.
        end
        PP = (-n .* x .* P .+ (n + lam2 - 1) .* P1) ./ (1 .- x .^ 2)
        dx = P ./ PP
        x = x .- dx
    end

    # Once more for derivatives:
    P = ones(length(x))
    P1 = zeros(length(x))
    for k in 1:n
        P2 = P1
        P1 = P
        P = r1[k] .* x .* P1 .- r2[k] .* P2   # P(x) is the orthogonal polynomial.
    end
    c2 = 1 .- x .* x
    PP = (-n .* x .* P .+ (n + lam2 - 1) .* P1) ./ c2   # P'(x).

    # Compute the weights:
    w = 1 ./ (c2 .* PP .^ 2)
    if n >= 20
        cte = gammaratio(n + 1, lam2 - 1)
        C = 4^(1 - lambda) * pi * cte / exp(2 * loggamma(lambda + 1))
    else
        C = 4^(1 - lambda) * pi * exp(loggamma(n + lam2) - loggamma(n + 1) - 2 * loggamma(lambda + 1))
    end
    C = C * lambda * lambda
    w = C .* w

    s = mod(n, 2)
    x = [-x[1:m-s]; x[m:-1:1]]
    w = [w[1:m-s]; w[m:-1:1]]

    # Compute the barycentric weights:
    ders = [PP[1:m-s]; PP[m:-1:1]]
    v = 1 ./ ders
    return x, w, v
end

# -------------------- Asymptotic method --------------------
function _ultrapts_asy(n, lambda)
    if n <= 21     # Use only interior formula:
        nbdy = floor(Int, 0.5 * (n + 1))
        x, w, v, t = _ultrapts_asy1(n, lambda, nbdy)
        return x, w, v, t
    end

    # Determine switch between interior and boundary regions:
    nbdy = 10  # Typically, the 10 nodes nearest the boundary.

    # Interior algorithm:
    x, w, v, t = _ultrapts_asy1(n, lambda, nbdy)

    # Boundary algorithm:
    x2, w2, v2, t2 = _ultrapts_asy2(n, lambda, nbdy)

    # Combine:
    bdyidx1 = n-(nbdy-1):n
    bdyidx2 = nbdy:-1:1
    x[bdyidx1] = x2
    w[bdyidx1] = w2
    v[bdyidx1] = v2
    t[bdyidx1] = t2

    # Reflect using symmetry:
    x[bdyidx2] = -x2
    w[bdyidx2] = w2
    v[bdyidx2] = v2
    t[bdyidx2] = pi .- t2
    return x, w, v, t
end

function _ultrapts_asy1(n, lambda, nbdy)
    # Algorithm for computing nodes and weights in the interior region.

    k = collect(floor(Int, (n + 1) / 2):-1:1)

    t0 = (k .- (1 - lambda) * 0.5) ./ (n + lambda) .* pi
    cos2 = cos.(t0) .^ 2
    # First-guess for theta-nodes:
    t = t0 .+ lambda * (1 - lambda) / (2 * (n + lambda)^2) .* (1 .- (6 .+ lambda *
            (1 - lambda) .* (9 .- 2 .* cos2)) ./ (12 * (n + lambda)^2 .*
            (1 .- cos2))) .* cot.(t0)

    if lambda > 0 && lambda < 1
        if mtrue(t .< t0)
            t = t0
        end
    end

    # Locate the boundary node:
    mint = t[end-nbdy+1]
    fi = findfirst(<(mint), t)
    idx = fi === nothing ? 0 : max(fi - 1, 1)

    # Newton iteration (no maximum number of iterations, as in MATLAB):
    dt = [Inf]
    while norm(dt, Inf) > sqrt(eps()) / 1000       # <-- Enough, as again below
        vals, ders = _ultrapts_feval_asy1(n, lambda, t, false)  # Evaluate via asy formulae
        dt = vals ./ ders                            # Newton step
        t = t .- dt
        dt = dt[1:idx-1]                             # Ignore boundary terms
    end
    vals, ders = _ultrapts_feval_asy1(n, lambda, t, false)  # Once more for good ders.
    t = t .- vals ./ ders

    # Constant for the weights:
    ratio1 = gammaratio(n + lambda, lambda)
    ratio2 = gammaratio(n + lambda, 1 - lambda)
    cte = 4^(-lambda) * pi * ratio1 * ratio2

    # Compute x, w, and v:
    x = cos.(t)
    w = (cte ./ ders .^ 2)
    v = sin.(t) ./ ders

    if isodd(n)
        x[1] = 0         # computed analytically
        t[1] = pi / 2    # computed analytically
        x = [-x[end:-1:2]; x]
        w = [w[end:-1:2]; w]
        v = -[v[end:-1:2]; v]
        t = [pi .- t[end:-1:2]; t]
    else
        x = [-x[end:-1:1]; x]
        w = [w[end:-1:1]; w]
        v = [-v[end:-1:1]; v]
        t = [pi .- t[end:-1:1]; t]
    end
    return x, w, v, t
end

function _ultrapts_feval_asy1(n, lambda, t, flag)
    # Evaluate the interior asymptotic formula at x = cos(t).

    # Number of terms in the expansion:
    r = mod(lambda, 2)
    if r == 0 || r == 1
        M = Int(lambda - 1)
    else
        M = 30
    end

    # Coefficients:
    # (collect: float-scalar-op-range would give a TwicePrecision range in Julia)
    c = cumprod(((1 - lambda) .+ collect(0:M-1)) ./ ((n + lambda - 1) .- collect(0:M-1)))
    d = cumprod(((1 + lambda) .+ collect(0:M-2)) ./ collect(2:M))
    d = lambda .* [1.0; d]
    c = [1.0; c .* d]

    M = M + 1
    L = length(t)
    Mlam = collect(0:M-1) .+ lambda
    Mnlam = n + lambda .- collect(0:M-1)
    onesMcotT = repeat(transpose(cot.(t)), M, 1)
    MnlamonesT = repeat(Mnlam, 1, L)
    MlamonesT = repeat(Mlam, 1, L)

    twoSinT = repeat(transpose(2 .* sin.(t)), M, 1)
    denom = cumprod(twoSinT; dims = 1) ./ (twoSinT) .^ (1 - lambda)

    if !flag
        alpha = MnlamonesT .* repeat(transpose(t), M, 1) .- (0.5 * pi) .* MlamonesT
        cosAlpha = cos.(alpha)
        sinAlpha = sin.(alpha)
    else
        # Hi-lo computation to squeeze an extra digit in the computation.
        k = collect(L:-1:1)
        ta = Float64.(Float32.(t))
        tb = t .- ta
        hi = n .* ta
        lo = n .* tb .+ lambda .* t
        pia = Float64(Float32(pi))
        pib = pi - pia
        dh = (hi .- (k .- 0.25) .* pia) .+ lo .- 0.5 * (lambda - 0.5) * pia .-
             (k .- 0.25 .+ 0.5 * (lambda - 0.5)) .* pib

        cosAlpha = zeros(M, L)
        sinAlpha = zeros(M, L)
        # Compute cosAlpha(1,:) using Taylor series:
        tmp = zeros(L)
        sgn = 1
        fact = 1.0
        DH = dh
        dh2 = dh .* dh
        for jj in 0:100
            dc = sgn .* DH ./ fact
            tmp = tmp .+ dc
            sgn = -sgn
            fact = fact * (2 * jj + 3) * (2 * jj + 2)
            DH = DH .* dh2
            if norm(dc, Inf) < eps() / 2000
                break
            end
        end
        tmp[2:2:end] .= -tmp[2:2:end]
        _, loc = mfindmax(abs.(tmp))
        tmp = sign(cos((n + lambda) * t[loc] - 0.5 * lambda * pi) * tmp[loc]) .* tmp
        cosAlpha[1, :] = tmp

        # Compute sinAlpha(1,:) using Taylor series:
        tmp = zeros(L)
        sgn = 1
        fact = 1.0
        DH = ones(L)
        dh2 = dh .* dh
        for jj in 0:100
            dc = sgn .* DH ./ fact
            tmp = tmp .+ dc
            sgn = -sgn
            fact = fact * (2 * jj + 2) * (2 * jj + 1)
            DH = DH .* dh2
            if norm(dc, Inf) < eps() / 2000
                break
            end
        end
        tmp[2:2:end] .= -tmp[2:2:end]
        _, loc = mfindmax(abs.(tmp))
        tmp = sign(sin((n + lambda) * t[loc] - 0.5 * lambda * pi) * tmp[loc]) .* tmp
        sinAlpha[1, :] = tmp

        # Compute cosAlpha(k,:) and sinAlpha(k,:) for k = 2,...,M:
        sint = sin.(t)
        cost = cos.(t)
        for kk in 2:M
            cosAlpha[kk, :] = sinAlpha[kk-1, :] .* cost .- cosAlpha[kk-1, :] .* sint
            sinAlpha[kk, :] = -(cosAlpha[kk-1, :] .* cost .+ sinAlpha[kk-1, :] .* sint)
        end
    end

    # Sum up all the terms:
    vals = vec(transpose(c) * (cosAlpha ./ denom))   # P(theta)
    numer = MnlamonesT .* sinAlpha .+ MlamonesT .* cosAlpha .* onesMcotT
    ders = -vec(transpose(c) * (numer ./ denom))     # (dP/dtheta)
    return vals, ders
end

function _ultrapts_asy2(n, lambda, nbdy)
    # Algorithm for computing nodes and weights near the boundary.

    k = collect(1.0:nbdy)

    # Choose initial guess:
    Lam = lambda * (1 - lambda)
    if lambda > 1 || lambda < 0
        N = sqrt((n + lambda)^2 + lambda * (1 - lambda) / 3)
        bz = besselroots(lambda - 0.5, nbdy)   # Approximates zeros of Bessel
        t = bz ./ N .- Lam / 90 .* (bz .^ 3 .+ 2 * (lambda^2 - lambda - 0.75) .* bz) ./ N^5
    else
        t0 = (k .- (1 - lambda) * 0.5) ./ (n + lambda) .* pi
        cos2 = cos.(t0) .^ 2
        t = t0 .+ lambda * (1 - lambda) / (2 * (n + lambda)^2) .* (1 .- (6 .+ lambda *
                (1 - lambda) .* (9 .- 2 .* cos2)) ./ (12 * (n + lambda)^2 .*
                (1 .- cos2))) .* cot.(t0)
        if mtrue(t .< t0)
            t = t0
        end
    end

    # The constants alpha and beta:
    a = lambda - 0.5
    b = a

    # Newton iteration:
    dt = [Inf]
    j = 0
    cut = 1:10
    local vals, ders
    while norm(dt, Inf) > sqrt(eps()) / 1000 && j < 20
        tB1, A2, tB2, A3, Ak, Cint, Dint, f2, v = _ultrapts_asy2_firstterms(a, b, t, n)
        Ak = Ak[cut]; Cint = Cint[cut, cut]; Dint = Dint[cut, cut]; f2 = f2[cut]; v = v[cut]
        vals, ders = _ultrapts_feval_asy2(n, lambda, a, Lam, t, false, tB1, A2, tB2, A3,
                                          Ak, Cint, Dint, f2, v)  # Evaluate via asymptotic formula.
        dt = vals ./ ders                    # Newton update.
        t = t .+ dt                          # Next iterate.
        j = j + 1
    end
    tB1, A2, tB2, A3, Ak, Cint, Dint, f2, v = _ultrapts_asy2_firstterms(a, b, t, n)
    Ak = Ak[cut]; Cint = Cint[cut, cut]; Dint = Dint[cut, cut]; f2 = f2[cut]; v = v[cut]
    vals, ders = _ultrapts_feval_asy2(n, lambda, a, Lam, t, true, tB1, A2, tB2, A3,
                                      Ak, Cint, Dint, f2, v)   # Evaluate via asymptotic formula.
    dt = vals ./ ders                        # Newton update
    t = t .+ dt

    # flip:
    t = t[nbdy:-1:1]
    ders = ders[nbdy:-1:1]

    # Constant for the weights:
    ratio = gammaratio(n + 2 * lambda, 1 - 2 * lambda)
    cte = 2^(2 * lambda + 1) * (n + lambda)^(2 * lambda - 1) * ratio

    # Revert to x-space:
    x = cos.(t)
    w = (cte ./ ders .^ 2)

    # Warning for underflow:
    if any(==(0), w)
        cheb_warn("CHEBFUN:ultrapts:largeNLAMDBA",
                  "Some WEIGHTS near the boundary region become zero due to overflow.")
    end # The overflow occurs on the computation of ders.^2

    # Constant for the barycentric weights:
    ratio = gammaratio(n + 2 * lambda, -lambda)
    C1 = 2^(2 * lambda + 0.5) / sqrt(pi) * (n + lambda)^(lambda - 0.5) * ratio
    v = sin.(t) ./ (ders ./ C1)  # barycentric weights with dP/dtheta computed such
    # that the first value is 1.
    return x, w, v, t
end

function _ultrapts_feval_asy2(n, lambda, a, Lam, t, flag, tB1, A2, tB2, A3, Ak, Cint, Dint, f2, v)
    # Evaluate the boundary asymptotic formula at x = cos(t).

    # Useful constants:
    rho = n + lambda
    rho2 = rho - 1
    A = Lam

    # Evaluate the Bessel functions:
    Ja = besselj.(a, rho .* t)
    Jb = besselj.(a + 1, rho .* t)
    Jbb = besselj.(a + 1, rho2 .* t)
    if !flag
        Jab = besselj.(a, rho2 .* t)
    else
        # In the final step, perform accurate evaluation
        Jab = _ultrapts_besselTaylor(-t, rho .* t, a)
    end

    # Evaluate functions for recursive definition of coefficients:
    gt = 2 * A .* (cot.(t) .- 1 ./ t)
    gtdx = 0.5 * A .* (4 ./ t .^ 2 .- csc.(t ./ 2) .^ 2 .- sec.(t ./ 2) .^ 2)
    tB0 = 0.25 .* gt
    A10 = a * A / 6
    A1 = gtdx ./ 8 .- (1 + 2 * a) / 8 .* gt ./ t .- gt .^ 2 ./ 32 .- A10
    # Higher terms:
    tB1t = tB1(t)
    A2t = A2(t)

    # VALS:
    vals = Ja .+ Jb .* tB0 ./ rho .+ Ja .* A1 ./ rho^2 .+ Jb .* tB1t ./ rho^3 .+ Ja .* A2t ./ rho^4
    # DERS:
    ders = Jab .+ Jbb .* tB0 ./ rho2 .+ Jab .* A1 ./ rho2^2 .+ Jbb .* tB1t ./ rho2^3 .+
           Jab .* A2t ./ rho2^4

    # Higher terms:
    tB2t = tB2(t)
    A3t = A3(t)
    dv = Jb .* tB2t ./ rho^5 .+ Ja .* A3t ./ rho^6
    vals = vals .+ dv
    dd = Jbb .* tB2t ./ rho2^5 .+ Jab .* A3t ./ rho2^6
    ders = ders .+ dd

    # Scaling:
    valstmp = vals
    denom = (sin.(t) ./ 2) .^ lambda
    vals = (sqrt.(t) ./ denom) .* valstmp   # P(theta)

    # Relation for derivative:
    C2 = n / (n + a) * (rho / rho2)^a
    ders = (-n * (2 * (n + lambda) - 1) .* cos.(t) .* valstmp .+ 2 * (n + a)^2 * C2 .* ders) ./
           (2 * (n + lambda) - 1)
    ders = ders .* (sqrt.(t) ./ (denom .* sin.(t)))   # dP(theta)

    # Increase terms as needed:
    if lambda > 1 || lambda < 0
        del = Inf
        deld = del
        k = 3          # Ak = A3 - A3(1)
        alph = lambda - 0.5  # constant
        while del > eps() && deld > eps() && k <= 60
            # Akp:
            Akp = Dint * Ak
            Akp = Akp .- Akp[1]
            Akp_t = Akp ./ t
            # Extrapolate point at t = 0:
            w = pi / 2 .- t[2:end]
            w[2:2:end] .= -w[2:2:end]
            w[end] = 0.5 * w[end]
            Akp_t[1] = sum(w .* Akp_t[2:end]) / sum(w)
            # tBk:
            tBk = -0.5 .* Akp .- (0.5 + alph) .* (Cint * Akp_t) .+ (0.5 .* Cint) * (f2 .* Ak)
            Bk = tBk ./ t
            Bk[1] = sum(w .* Bk[2:end]) / sum(w)
            # Ak1:
            K = Cint * (f2 .* tBk)
            Ak1 = 0.5 .* (Dint * tBk) .- (0.5 + alph) .* Bk .- 0.5 .* K
            Ak1 = Ak1 .- Ak1[1]
            Atemp = Ak1
            # Make function for output:
            tBkt = bary(t, tBk, t, v)
            Ak1t = bary(t, Ak1, t, v)
            # Update:
            dv = Jb .* tBkt ./ rho^(2 * k + 1) .+ Ja .* Ak1t ./ rho^(2 * k + 2)
            dd = Jbb .* tBkt ./ rho2^(2 * k + 1) .+ Jab .* Ak1t ./ rho2^(2 * k + 2)
            del = sqrt.(t) .* dv ./ denom
            vals = vals .+ del   # P(theta)
            deld = ((-n * (2 * (n + lambda) - 1) .* cos.(t) .* dv .+ 2 * (n + a)^2 * C2 .* dd) ./
                    (2 * (n + lambda) - 1)) .* (sqrt.(t) ./ (denom .* sin.(t)))
            ders = ders .+ deld  # dP(theta)
            k = k + 1
            Ak = Atemp
            del = norm(del ./ vals, Inf)
            deld = norm(deld ./ ders, Inf)
        end
    end
    return vals, ders
end

function _ultrapts_besselTaylor(t, z, a)
    #BESSELTAYLOR    Accurate evaluation of Bessel function J_A for asy2.
    # BESSELTAYLOR(T, Z, A) evaluates J_A(Z+T) by a Taylor series expansion
    # about Z.
    npts = length(t)
    kmax = 30
    H = [t[i]^k for k in 0:kmax, i in 1:npts]          # (kmax+1) x npts
    # Compute coefficients in Taylor series:
    Bjk = [besselj(a + nu, z[i]) for i in 1:npts, nu in -kmax:kmax]
    # nck(k, l+1) = nchoosek(k, l)  (abs(pascal(floor(1.25*kmax), 1)) without row 1)
    AA = [Bjk[:, kmax+1] zeros(npts, kmax)]
    fact = 1.0
    for k in 1:kmax
        sgn = 1
        for l in 0:k
            AA[:, k+1] = AA[:, k+1] .+ sgn * Float64(binomial(k, l)) .* Bjk[:, kmax+2*l-k+1]
            sgn = -sgn
        end
        fact = k * fact
        AA[:, k+1] = AA[:, k+1] ./ 2^k ./ fact
    end
    # Evaluate Taylor series:
    Ja = zeros(npts)
    for k in 1:npts
        Ja[k] = dot(AA[k, :], H[:, k])
    end
    return Ja
end

function _ultrapts_asy2_firstterms(alph, bet, theta, n)
    # Compute the first terms in asy2 boundary formula.

    # These constants are more useful than alph and bet:
    A = (0.25 - alph^2)
    B = (0.25 - bet^2)

    # For now, just work on half of the domain:
    c = max(maximum(theta), 0.5)

    # Use 10 Chebyshev modes on [0, c] (more if n is small)
    if n < 30
        N = ceil(Int, 40 - n)
    elseif n >= 30 && c > pi / 2 - 0.5
        N = 15
    else
        N = 10
    end
    Nm1 = N - 1

    # Scaled 2nd-kind Chebyshev points and barycentric weights:
    t = 0.5 * c .* (sin.(pi .* collect(-Nm1:2:Nm1) ./ (2 * Nm1)) .+ 1)
    v = [0.5; ones(Nm1)]
    v[2:2:end] .= -1
    v[end] = 0.5 * v[end]

    # The g's:
    g = A .* (cot.(t ./ 2) .- 2 ./ t) .- B .* tan.(t ./ 2)
    gp = A .* (2 ./ t .^ 2 .- 0.5 .* csc.(t ./ 2) .^ 2) .- 0.5 * (0.25 - bet^2) .* sec.(t ./ 2) .^ 2
    gpp = A .* (-4 ./ t .^ 3 .+ 0.25 .* sin.(t) .* csc.(t ./ 2) .^ 4) .- 4 * B .* sin.(t ./ 2) .^ 4 .* csc.(t) .^ 3
    g[1] = 0
    gp[1] = -A / 6 - 0.5 * B
    gpp[1] = 0

    # B0:
    B0 = 0.25 .* g ./ t
    B0p = 0.25 .* (gp ./ t .- g ./ t .^ 2)
    B0[1] = 0.25 * (-A / 6 - 0.5 * B)
    B0p[1] = 0

    # A1:
    A10 = alph * (A + 3 * B) / 24
    A1 = 0.125 .* gp .- (1 + 2 * alph) / 2 .* B0 .- g .^ 2 ./ 32 .- A10
    A1p = 0.125 .* gpp .- (1 + 2 * alph) / 2 .* B0p .- gp .* g ./ 16
    A1p_t = A1p ./ t
    A1p_t[1] = -A / 720 - A^2 / 576 - A * B / 96 - B^2 / 64 - B / 48 + alph * (A / 720 + B / 48)

    # Make f accurately: (Taylor series approx for small t)
    fcos = B ./ (2 .* cos.(t ./ 2)) .^ 2
    f = -A .* (1 / 12 .+ t .^ 2 ./ 240 .+ t .^ 4 ./ 6048 .+ t .^ 6 ./ 172800 .+ t .^ 8 ./ 5322240 .+
               691 .* t .^ 10 ./ 118879488000 .+ t .^ 12 ./ 5748019200 .+
               3617 .* t .^ 14 ./ 711374856192000 .+ 43867 .* t .^ 16 ./ 300534953951232000)
    idx = t .> 0.5
    ti = t[idx]
    f[idx] = A .* (1 ./ ti .^ 2 .- 1 ./ (2 .* sin.(ti ./ 2)) .^ 2)
    f = f .- fcos

    # Integrals for B1: (Note that N isn't large, so we don't need to be fancy).
    C = chebcolloc2_cumsummat(N) .* (0.5 * c)
    D = chebcolloc2_diffmat(N) .* (2 / c)
    I = (C * A1p_t)
    J = (C * (f .* A1))

    # B1:
    tB1 = -0.5 .* A1p .- (0.5 + alph) .* I .+ 0.5 .* J
    tB1[1] = 0
    B1 = tB1 ./ t
    B1[1] = A / 720 + A^2 / 576 + A * B / 96 + B^2 / 64 + B / 48 +
            alph * (A^2 / 576 + B^2 / 64 + A * B / 96) - alph^2 * (A / 720 + B / 48)

    # A2:
    K = C * (f .* tB1)
    A2 = 0.5 .* (D * tB1) .- (0.5 + alph) .* B1 .- 0.5 .* K
    A2 = A2 .- A2[1]

    # A2p:
    A2p = D * A2
    A2p = A2p .- A2p[1]
    A2p_t = A2p ./ t
    # Extrapolate point at t = 0:
    w = pi / 2 .- t[2:end]
    w[2:2:end] .= -w[2:2:end]
    w[end] = 0.5 * w[end]
    A2p_t[1] = sum(w .* A2p_t[2:end]) / sum(w)

    # B2:
    tB2 = -0.5 .* A2p .- (0.5 + alph) .* (C * A2p_t) .+ (0.5 .* C) * (f .* A2)
    B2 = tB2 ./ t
    B2[1] = sum(w .* B2[2:end]) / sum(w)

    # A3:
    K = C * (f .* tB2)
    A3 = 0.5 .* (D * tB2) .- (0.5 + alph) .* B2 .- 0.5 .* K
    A3 = A3 .- A3[1]

    Ak = A3

    # Make function for output
    tB1f = theta -> bary(theta, tB1, t, v)
    A2f = theta -> bary(theta, A2, t, v)
    tB2f = theta -> bary(theta, tB2, t, v)
    A3f = theta -> bary(theta, A3, t, v)
    return tB1f, A2f, tB2f, A3f, Ak, C, D, f, v
end
