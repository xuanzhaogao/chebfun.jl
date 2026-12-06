# Port of hermpts.m (Gauss-Hermite points and weights).

"""
    x = hermpts(n)
    x = hermpts(n, method)        (method = "GW", "GLR", "REC", "LAG", "ASY")
    x = hermpts(n, type)          (type = "phys" (default) or "prob")
    x = hermpts(n, method, type)  (options in any order)
    x, w, v = hermpts(n, ...; nargout=3)

Port of hermpts.m: the `n` Hermite points `x` (column Vector), the
Gauss-Hermite weights `w` (a MATLAB row vector, returned as a Vector) and
barycentric weights `v`.  "phys" uses the weight exp(-x^2), "prob" the weight
exp(-x^2/2).  Default method: GW for n < 21, REC for n < 200, ASY otherwise.
Outputs beyond `x` are returned (as a tuple) only when `nargout > 1`.
"""
function hermpts(n::Real, varargin...; nargout::Int = 1)
    # Defaults:
    method = "default"
    type = "phys"

    if n < 0
        cheb_error("CHEBFUN:hermpts:n", "First input should be a positive integer.")
    end

    # Return empty vector if n = 0.
    if n == 0
        return _point_grids_legacy_output(nargout, Float64[], Float64[], Float64[])
    end
    n = Int(n)

    # Check the inputs
    for s0 in varargin
        s = String(s0)
        ls = lowercase(s)
        if ls == "gw"
            method = "GW"
        elseif ls == "glr"
            method = "GLR"
        elseif ls == "rec"
            method = "REC"
        elseif ls == "lag"
            method = "LAG"
        elseif ls == "asy"
            method = "ASY"
        elseif length(ls) >= 3 && ls[1:3] == "phy"
            type = "phys"
        elseif length(ls) >= 3 && ls[1:3] == "pro"
            type = "prob"
        else
            cheb_error("CHEBFUN:hermpts:input", "Unrecognised input string; " * s * ".")
        end
    end

    probabilist = type == "prob"
    if n > 1 && method == "LAG"
        result = Tuple{Vector{Float64},Vector{Float64},Matrix{Float64}}
        rule = _quadrature_run(result, _hermpts_lag, (n, probabilist))
    else
        rule = _hermpts_rule(n, method, probabilist)
    end
    return _point_grids_legacy_output(nargout, rule...)
end

function _hermpts_rule(n::Int, method::String, probabilist::Bool)
    if n == 1
        x, w, v = [0.0], [sqrt(pi)], [1.0]
    else
        rule = if (n < 21 && method == "default") || method == "GW"
            _hermpts_gw
        elseif method == "GLR"
            _hermpts_glr
        elseif (n < 200 && method == "default") || method == "REC"
            _hermpts_rec
        else
            _hermpts_asy
        end
        x, w, v = _quadrature_run(NTuple{3,Vector{Float64}}, rule, (n,))
    end

    x, w = _hermpts_normalize(x, w, probabilist)
    return x, w, v
end

function _hermpts_gw(n)
    # GW, see [1]
    beta = sqrt.(0.5 .* collect(1:n-1))              # 3-term recurrence coeffs
    T = diagm(1 => beta, -1 => beta)          # Jacobi matrix
    D, V = eigen(Symmetric(T))                # Eigenvalue decomposition
    indx = msortperm(D)
    x = D[indx]                               # Hermite points
    w = sqrt(pi) .* V[1, indx] .^ 2           # weights
    v = abs.(V[1, indx])                      # Barycentric weights
    v = v ./ maximum(v)                       # Normalize
    v[2:2:n] .= -v[2:2:n]

    # Enforce symmetry:
    h = div(n, 2)
    ii = 1:h
    x = x[ii]
    w = w[ii]
    vmid = v[h+1]
    v = v[ii]
    if isodd(n)
        x = [x; 0.0; -x[end:-1:1]]
        w = [w; sqrt(pi) - sum(2 .* w); w[end:-1:1]]
        v = [v; vmid; v[end:-1:1]]
    else
        x = [x; -x[end:-1:1]]
        w = [w; w[end:-1:1]]
        v = [v; -v[end:-1:1]]
    end
    return x, w, v
end

function _hermpts_glr(n)
    # GLR, see [2]
    x, ders = _hermpts_alg0_Herm(n)          # Nodes and H_n'(x)
    w = (2 .* exp.(-x .^ 2) ./ ders .^ 2)    # Quadrature weights
    v = exp.(-x .^ 2 ./ 2) ./ ders           # Barycentric weights
    v = v ./ maximum(abs.(v))                # Normalize
    if iseven(n)
        ii = (div(n, 2)+1):n
        v[ii] .= -v[ii]
    end
    return x, w, v
end

# The MATLAB LAG route returns a matrix of barycentric weights.
function _hermpts_lag(n::Int, probabilist::Bool)
    if isodd(n) # Odd n
        nh = div(n - 1, 2)
        x, w = _lagpts_rule(nh, (0.0, Inf), "default", 1 / 2)
        nh = Float64(nh)   # (a double in MATLAB: avoid Int overflow in nh^10)
        w = w ./ x ./ 2
        fac = 1.0                  # factorial(nh) (MATLAB: cumprod in double)
        for k in 1:nh
            fac *= k
        end
        w0 = pi * fac / n / gamma(nh + 1 / 2)
        if nh > 64
            ratio = 1 + 1 / 8 / nh + 1 / 128 / nh^2 - 5 / 1024 / nh^3 - 21 / 32768 / nh^4 +
                    399 / 262144 / nh^5 + 869 / 4194304 / nh^6 - 39325 / 33554432 / nh^7 -
                    334477 / 2147483648 / nh^8 + 28717403 / 17179869184 / nh^9 +
                    59697183 / 274877906944 / nh^10
            w0 = pi * ratio / n * sqrt(nh)
        end
        w = [w[end:-1:1]; w0; w]
        x = sqrt.(x)
        x = [-x[end:-1:1]; 0.0; x]
    else
        x, w = _lagpts_rule(div(n, 2), (0.0, Inf), "default", -1 / 2)
        x = sqrt.(x)
        x = [-x[end:-1:1]; x]
        w = [w[end:-1:1]; w] ./ 2
    end
    # Barycentric weights.  (In MATLAB, (-1).^(0:n-1)' .* sqrt(w) with the
    # row vector w expands to an n x n matrix; this is mirrored here.)
    v = (-1.0) .^ (0:n-1) .* transpose(sqrt.(w)) ./ sqrt(maximum(w))
    x, w = _hermpts_normalize(x, w, probabilist)
    return x, w, v
end

function _hermpts_normalize(x::Vector{Float64}, w::Vector{Float64}, probabilist::Bool)
    # Normalise so that sum(w) = sqrt(pi)
    w = (sqrt(pi) / sum(w)) .* w

    if probabilist
        x = x .* sqrt(2)
        w = w .* sqrt(2)
    end
    return x, w
end

########################## Routines for GLR algorithm ##########################
# Driver for GLR.
function _hermpts_alg0_Herm(n)
    # Compute coefficients of H_m(0), H_m'(0), m = 0,..,N.
    Hm2 = 0.0
    Hm1 = pi^(-1 / 4)
    Hpm2 = 0.0
    Hpm1 = 0.0
    H = 0.0
    Hp = 0.0
    for k in 0:n-1
        H = -sqrt(k / (k + 1)) * Hm2
        Hp = sqrt(2 / (k + 1)) * Hm1 - sqrt(k / (k + 1)) * Hpm2
        Hm2 = Hm1
        Hm1 = H
        Hpm2 = Hpm1
        Hpm1 = Hp
    end

    # allocate storage
    roots = zeros(n)
    ders = zeros(n)
    if isodd(n)
        # zero is a root:
        roots[div(n - 1, 2)] = 0
        ders[div(n + 1, 2)] = Hp
    else
        # find first root:
        roots[div(n, 2)+1], ders[div(n, 2)+1] = _hermpts_alg2_Herm(H, n)
    end

    # compute roots and derivatives.
    roots, ders = _hermpts_alg1_Herm(roots, ders)
    return roots, ders
end

# Main algorithm for GLR
function _hermpts_alg1_Herm(roots, ders)
    n = length(roots)
    s = mod(n, 2)
    N = div(n - s, 2)

    # number of terms in Taylor expansion
    m = 30

    # initialise
    hh1 = ones(m + 1)
    u = zeros(m + 1)
    up = zeros(m + 1)

    for j in (N+1):(n-1)
        # previous root
        x = roots[j]

        # initial approx
        h = _hermpts_rk2_Herm(pi / 2, -pi / 2, x, n) - x

        # scaling
        M = 1 / h

        # recurrence relation for Hermite polynomials
        c1 = -(2 * n + 1 - x^2) / M^2
        c2 = 2 * x / M^3
        c3 = 1 / M^4
        u[1] = 0
        u[2] = ders[j] / M
        u[3] = 0.5 * c1 * u[1]
        u[4] = (c1 * u[2] + c2 * u[1]) / 6
        up[1] = u[2]
        up[2] = 2 * u[3] * M
        up[3] = 3 * u[4] * M
        up[m+1] = 0

        for k in 2:m-2
            u[k+3] = (c1 * u[k+1] + c2 * u[k] + c3 * u[k-1]) / ((k + 1) * (k + 2))
            up[k+2] = (k + 2) * u[k+3] * M
        end

        # Flip for more accuracy in inner product calculation.
        u = u[m+1:-1:1]
        up = up[m+1:-1:1]

        # Newton iteration
        hh = copy(hh1)
        hh[end] = M
        step = Inf
        l = 0
        z = zeros(m)
        while abs(step) > eps() && l < 10
            l = l + 1
            step = dot(u, hh) / dot(up, hh)
            h = h - step
            # powers of h (This is the fastest way!)
            hh = [M; cumprod(M * h .+ z)]
            # flip for more accuracy in inner product
            hh = hh[end:-1:1]
        end

        # update
        roots[j+1] = x + h
        ders[j+1] = dot(up, hh)
    end

    # nodes are symmetric
    roots[1:N+s] = -roots[n:-1:N+1]
    ders[1:N+s] = ders[n:-1:N+1]
    return roots, ders
end

# find the first root (note H_n'(0) = 0)
function _hermpts_alg2_Herm(Hn0, n)
    # advance ODE via Runge-Kutta for initial approx
    x1 = _hermpts_rk2_Herm(0.0, -pi / 2, 0.0, n)

    # number of terms in Taylor expansion
    m = 30

    # scaling
    M = 1 / x1
    # initialise
    u = zeros(m + 1)
    up = zeros(m + 1)

    # recurrence relation for Legendre polynomials
    u[1] = Hn0
    u[3] = -0.5 * (2 * n + 1) * u[1] / M^2
    up[1] = 0
    up[2] = 2 * u[3] * M
    for k in 2:2:m-2
        u[k+3] = (-(2 * n + 1) * u[k+1] / M^2 + u[k-1] / M^4) / ((k + 1) * (k + 2))
        up[k+2] = (k + 2) * u[k+3] * M
    end

    # flip for more accuracy in inner product calculation
    u = u[m+1:-1:1]
    up = up[m+1:-1:1]

    z = zeros(m)
    x1k = [M; cumprod(M * x1 .+ z)]
    step = Inf
    l = 0
    # Newton iteration
    while abs(step) > eps() && l < 10
        l = l + 1
        step = dot(u, x1k) / dot(up, x1k)
        x1 = x1 - step
        # powers of h (This is the fastest way!)
        x1k = [1; cumprod(M * x1 .+ z)]
        x1k = x1k[end:-1:1]
    end

    # Update derivative
    d1 = dot(up, x1k)
    return x1, d1
end

# Runge-Kutta for Hermite Equation
function _hermpts_rk2_Herm(t, tn, x, n)
    m = 10
    h = (tn - t) / m
    for j in 1:m
        k1 = -h / (sqrt(2 * n + 1 - x^2) - 0.5 * x * sin(2 * t) / (2 * n + 1 - x^2))
        t = t + h
        k2 = -h / (sqrt(2 * n + 1 - (x + k1)^2) - 0.5 * x * sin(2 * t) / (2 * n + 1 - (x + k1)^2))
        x = x + 0.5 * (k1 + k2)
    end
    return x
end

########################## Routines for ASY algorithm ##########################
function _hermpts_asy(n)
    # HERMPTS_ASY, fast and accurate Hermite nodes and weights using asymptotic
    # expansions.
    return _hermpts_fold(n, _hermpts_asy0(n))
end

function _hermpts_fold(n, rule::NTuple{3,Vector{T}}) where {T}
    x, w, v = rule
    if mod(n, 2) == 1                              # fold out
        x = [-x[end:-1:1]; x[2:end]]
        w = [w[end:-1:1]; w[2:end]]
        w = (sqrt(pi) / sum(w)) .* w
        v = [v[end:-1:1]; v[2:end]]
        v = v ./ maximum(abs.(v))
    else
        x = [-x[end:-1:1]; x]
        w = [w[end:-1:1]; w]
        w = (sqrt(pi) / sum(w)) .* w
        v = [v[end:-1:1]; -v]
        v = v ./ maximum(abs.(v))
    end
    return convert(NTuple{3,Vector{Float64}}, (x, w, v))
end

# Compute Hermite nodes and weights using asymptotic formula
function _hermpts_asy0(n)
    x0 = _hermpts_HermiteInitialGuesses(n)   # get initial guesses
    return _hermpts_asy0(n, x0)
end

function _hermpts_asy0(n, x0::Vector{T}) where {T}
    t0 = x0 ./ sqrt(2 * n + 1)
    theta0 = acos.(t0)                        # convert to theta-variable
    val = similar(theta0)
    dval = similar(theta0)
    for k in 1:20
        val, dval = _hermpts_hermpoly_asy_airy(n, theta0)
        dt = -val ./ (sqrt(2) * sqrt(2 * n + 1) .* dval .* sin.(theta0))
        theta0 = theta0 .- dt                  # Newton update
        if norm(dt, Inf) < sqrt(eps()) / 10
            break
        end
    end
    t0 = cos.(theta0)
    x = sqrt(2 * n + 1) .* t0                  # back to x-variable
    ders = x .* val .+ sqrt(2) .* dval
    w = exp.(-x .^ 2) ./ ders .^ 2             # quadrature weights
    v = exp.(-x .^ 2 ./ 2) ./ ders             # Barycentric weights
    return (x, w, v)::NTuple{3,Vector{T}}
end

# HERMPOLY_ASY evaluation hermite poly using Airy asymptotic formula in
# theta-space.
function _hermpts_hermpoly_asy_airy(n, theta)
    # Evaluate the same terms at each angle without compiling nested
    # broadcast expressions for the asymptotic polynomials.
    samples = map(t -> _hermpts_hermpoly_asy_airy_at(n, t), theta)
    return first.(samples), last.(samples)
end

function _hermpts_hermpoly_asy_airy_at(n, theta)
    musq = 2 * n + 1
    cosT = cos(theta)
    sinT = sin(theta)
    sin2T = 2 * cosT * sinT
    eta = 0.5 * theta - 0.25 * sin2T
    chi = -(3 * eta / 2) ^ (2 / 3)
    phi = (-chi / sinT ^ 2) ^ (1 / 4)
    C = 2 * sqrt(pi) * musq^(1 / 6) * phi
    Airy0 = real(airyai(musq ^ (2 / 3) * chi))
    Airy1 = real(airyaiprime(musq ^ (2 / 3) * chi))

    # Terms in (12.10.43):
    a0 = 1
    b0 = 1
    a1 = 15 / 144
    b1 = -7 / 5 * a1
    a2 = 5 * 7 * 9 * 11 / 2 / 144^2
    b2 = -13 / 11 * a2
    a3 = 7 * 9 * 11 * 13 * 15 * 17 / 6 / 144^3
    b3 = -19 / 17 * a3

    # u polynomials in (12.10.9)
    u0 = 1
    u1 = (cosT ^ 3 - 6 * cosT) / 24
    u2 = (-9 * cosT ^ 4 + 249 * cosT ^ 2 + 145) / 1152
    u3 = (-4042 * cosT ^ 9 + 18189 * cosT ^ 7 - 28287 * cosT ^ 5 - 151995 * cosT ^ 3 - 259290 * cosT) / 414720

    # first term
    A0 = 1
    val = A0 * Airy0

    # second term
    B0 = -(a0 * phi ^ 6 * u1 + a1 * u0) / chi ^ 2
    val = val + B0 * Airy1 / musq ^ (4 / 3)

    # third term
    A1 = (b0 * phi ^ 12 * u2 + b1 * phi ^ 6 * u1 + b2 * u0) / chi ^ 3
    val = val + A1 * Airy0 / musq ^ 2

    # fourth term
    B1 = -(phi ^ 18 * u3 + a1 * phi ^ 12 * u2 + a2 * phi ^ 6 * u1 + a3 * u0) / chi ^ 5
    val = val + B1 * Airy1 / musq ^ (4 / 3 + 2)

    val = C * val

    ## Derivative
    eta = 0.5 * theta - 0.25 * sin2T
    chi = -(3 * eta / 2) ^ (2 / 3)
    phi = (-chi / sinT ^ 2) ^ (1 / 4)
    C = sqrt(2 * pi) * musq^(1 / 3) / phi

    # v polynomials in (12.10.10)
    v0 = 1
    v1 = (cosT ^ 3 + 6 * cosT) / 24
    v2 = (15 * cosT ^ 4 - 327 * cosT ^ 2 - 143) / 1152
    v3 = (259290 * cosT + 238425 * cosT ^ 3 - 36387 * cosT ^ 5 + 18189 * cosT ^ 7 -
          4042 * cosT ^ 9) / 414720

    # first term
    C0 = -(b0 * phi ^ 6 * v1 + b1 * v0) / chi
    dval = C0 * Airy0 / musq ^ (2 / 3)

    # second term
    D0 = a0 * v0
    dval = dval + D0 * Airy1

    # third term
    C1 = -(phi ^ 18 * v3 + b1 * phi ^ 12 * v2 + b2 * phi ^ 6 * v1 + b3 * v0) / chi ^ 4
    dval = dval + C1 * Airy0 / musq ^ (2 / 3 + 2)

    # fourth term
    D1 = (a0 * phi ^ 12 * v2 + a1 * phi ^ 6 * v1 + a2 * v0) / chi ^ 3
    dval = dval + D1 * Airy1 / musq ^ 2

    dval = C * dval
    return val, dval
end

function _hermpts_HermiteInitialGuesses(n)
    # Initial guesses for Hermite zeros.
    #
    # [1] L. Gatteschi, Asymptotics and bounds for the zeros of Laguerre
    # polynomials: a survey, J. Comput. Appl. Math., 144 (2002), pp. 7-27.
    #
    # [2] F. G. Tricomi, Sugli zeri delle funzioni di cui si conosce una
    # rappresentazione asintotica, Ann. Mat. Pura Appl. 26 (1947), pp. 283-300.

    # Gatteschi formula involving airy roots [1].
    # These initial guess are good near x = sqrt(n+1/2);
    if mod(n, 2) == 1
        m = div(n - 1, 2)
        bess = collect(1:m) .* pi
        a = 0.5
    else
        m = div(n, 2)
        bess = (collect(0:m-1) .+ 0.5) .* pi
        a = -0.5
    end
    nu = 4 * m + 2 * a + 2
    T = t -> t .^ (2 / 3) .* (1 .+ 5 / 48 .* t .^ (-2) .- 5 / 36 .* t .^ (-4) .+ (77125 / 82944) .* t .^ (-6) .-
                                108056875 / 6967296 .* t .^ (-8) .+ 162375596875 / 334430208 .* t .^ (-10))
    airyrts = -T(3 / 8 * pi .* (4 .* collect(1:m) .- 1))
    airyrts_exact = [-2.338107410459762,           # Exact Airy roots.
        -4.087949444130970,
        -5.520559828095555,
        -6.786708090071765,
        -7.944133587120863,
        -9.022650853340979,
        -10.040174341558084,
        -11.008524303733260,
        -11.936015563236262,
        -12.828776752865757]
    # correct first 10 (MATLAB grows airyrts if m < 10).
    if length(airyrts) < 10
        airyrts = [airyrts; zeros(10 - length(airyrts))]
    end
    airyrts[1:10] = airyrts_exact
    x_init = msqrt(nu .+ 2^(2 / 3) .* airyrts .* nu^(1 / 3) .+
                   1 / 5 * 2^(4 / 3) .* airyrts .^ 2 .* nu^(-1 / 3) .+
                   (11 / 35 - a^2 .- 12 / 175 .* airyrts .^ 3) ./ nu .+
                   (16 / 1575 .* airyrts .+ 92 / 7875 .* airyrts .^ 4) .* 2^(2 / 3) .* nu^(-5 / 3) .-
                   (15152 / 3031875 .* airyrts .^ 5 .+ 1088 / 121275 .* airyrts .^ 2) .* 2^(1 / 3) .* nu^(-7 / 3))::Union{Vector{Float64},Vector{ComplexF64}}
    x_init_airy = real.(x_init[end:-1:1])::Vector{Float64}

    # Tricomi initial guesses. Equation (2.1) in [1]. Originally in [2].
    # These initial guesses are good near x = 0 . Note: zeros of besselj(+/-.5,x)
    # are integer and half-integer multiples of pi.
    # x_init_bess =  bess/sqrt(nu).*sqrt((1+ (bess.^2+2*(a^2-1))/3/nu^2) );
    Tnk0 = fill(pi / 2, m)
    nu = (4 * m + 2 * a + 2)
    rhs = (4 * m .- 4 .* collect(1:m) .+ 3) ./ nu .* pi

    for k in 1:7
        val = Tnk0 .- sin.(Tnk0) .- rhs
        dval = 1 .- cos.(Tnk0)
        dTnk0 = val ./ dval
        Tnk0 = Tnk0 .- dTnk0
    end

    tnk = cos.(Tnk0 ./ 2) .^ 2
    x_init_sin = msqrt(nu .* tnk .- (5 ./ (4 .* (1 .- tnk) .^ 2) .- 1 ./ (1 .- tnk) .- 1 .+ 3 * a^2) ./ 3 ./ nu)::Union{Vector{Float64},Vector{ComplexF64}}
    return _hermpts_join_guesses(x_init_sin, x_init_airy, m, n)
end

function _hermpts_join_guesses(x_init_sin::Vector{T}, x_init_airy::Vector{Float64}, m, n) where {T}
    # Patch together
    p = 0.4985 + eps()
    x_init = T[x_init_sin[1:floor(Int, p * n)]; x_init_airy[ceil(Int, p * n):end]]

    if mod(n, 2) == 1
        x_init = T[0; x_init]
        x_init = x_init[1:m+1]
    else
        x_init = x_init[1:m]
    end
    return x_init
end

########################## Routines for REC algorithm ##########################
function _hermpts_rec(n)
    # Compute Hermite nodes and weights using Newton iteration with the
    # three-term recurrence.
    x0 = _hermpts_HermiteInitialGuesses(n)
    return _hermpts_rec(n, x0)
end

function _hermpts_rec(n, x0::Vector)
    x0 = x0 .* sqrt(2)
    for kk in 1:10
        val, dval = _hermpts_hermpoly_rec(n, x0)
        dx = val ./ dval
        dx[isnan.(dx)] .= 0
        x0 = x0 .- dx
        if norm(dx, Inf) < sqrt(eps())
            break
        end
    end
    _, dval = _hermpts_hermpoly_rec(n, x0)      # Compute derivatives once more.
    x = x0 ./ sqrt(2)
    w = exp.(-x .^ 2) ./ dval .^ 2              # Quadrature weights
    v = exp.(-x .^ 2 ./ 2) ./ dval              # Barycentric weights

    return _hermpts_fold(n, (x, w, v))
end

# Evaluation of scaled Hermite poly using recurrence
function _hermpts_hermpoly_rec(n, x0)
    # evaluate:
    Hold = exp.(-x0 .^ 2 ./ 4)
    H = x0 .* exp.(-x0 .^ 2 ./ 4)
    Hnew = H
    for k in 1:n-1
        Hnew = (x0 .* H ./ sqrt(k + 1) .- Hold ./ sqrt(1 + 1 / k))
        Hold = H
        H = Hnew
    end
    # evaluate derivative:
    val = Hnew
    dval = (-x0 .* Hnew .+ n^(1 / 2) .* Hold)
    return val, dval
end
