# Port of jacpts.m (Gauss-Jacobi points and weights).

"""
    x = jacpts(n, alpha, beta)
    x = jacpts(n, alpha, beta, interval)
    x = jacpts(n, alpha, beta, method)          (method = "default", "GW", "ASY", "REC")
    x = jacpts(n, alpha, beta, interval, method)
    x, w, v = jacpts(n, alpha, beta, ...; nargout=3)

Port of jacpts.m: Gauss-Jacobi nodes `x` (column Vector), weights `w` (MATLAB
row vector, returned as a Vector) and barycentric weights `v` for the weight
function (1-x)^alpha (1+x)^beta.  Outputs beyond `x` are returned (as a
tuple) only when `nargout > 1`.
"""
function jacpts(n::Real, a::Real, b::Real, int = nothing, meth = nothing; nargout::Int = 1)
    interval = [-1.0, 1.0]
    method = "default"
    method_set = false

    if a <= -1 || b <= -1
        cheb_error("CHEBFUN:jacpts:sizeAB", "Alpha and beta must be greater than -1.")
    elseif a != b && max(a, b) > 5
        cheb_warn("CHEBFUN:jacpts:largeAB",
                  "ALPHA~=BETA and MAX(ALPHA, BETA) > 5. Results may not be accurate.")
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
            if lowercase(method) == "glr"
                cheb_error("CHEBFUN:jacpts:glr", "The GLR algorithm is no longer supported.")
            end
            cheb_error("CHEBFUN:jacpts:inputs", "Unrecognised input string: " * method)
        end
    end

    if any(isinf, interval)
        cheb_error("CHEBFUN:jacpts:infinterval",
                   "JACPTS() does not yet support infinite intervals")
    elseif length(interval) > 2
        cheb_warn("CHEBFUN:legpts:domain",
                  "Piecewise intervals are not supported and will be ignored.")
        interval = interval[[1, end]]
    end

    out(x, w, v) = nargout <= 1 ? x : (x, w, v)[1:min(nargout, 3)]

    if n < 0
        cheb_error("CHEBFUN:jacpts:n", "First input should be a positive number.")
    end
    n = Int(n)
    if n == 0
        return out(Float64[], Float64[], Float64[])
    elseif n == 1
        x0 = (b - a) / (a + b + 2)
        x = [(interval[2] - interval[1]) / 2 * (x0 + 1) + interval[1]]
        w = [(interval[2] - interval[1])^(a + b + 1) * beta(a + 1, b + 1)]
        return out(x, w, [1.0])
    end

    # Special cases:
    if a == b
        if a == 0           # Gauss-Legendre: alpha = beta = 0
            x, w, v = legpts(n, method; nargout = 3)
            x, w = _jacpts_rescale(x, w, interval, a, b)
            return out(x, w, v)
        elseif a == -0.5    # Gauss-Chebyshev: alpha = beta = -.5
            x, _, v = chebpts(n, interval, 1; nargout = 3)
            w = fill(pi / n, n)
            _, w = _jacpts_rescale(x, w, interval, a, b)
            return out(x, w, v)
        elseif a == 0.5     # Gauss-Chebyshev2: alpha = beta = .5
            x = chebpts(n + 2, 2)
            x = x[2:n+1]
            w = pi / (n + 1) .* (1 .- x .^ 2)
            v = (1 .- x .^ 2)
            v[2:2:end] .= -v[2:2:end]
            x, w = _jacpts_rescale(x, w, interval, a, b)
            return out(x, w, v)
        else                # Gauss-Gegenbauer: alpha = beta
            lambda = a + 0.5
            x, w, v = ultrapts(n, lambda, interval; nargout = 3)
            return out(x, w, v)
        end
    end

    # Choose an algorithm:
    if n < 20 || (n < 100 && !method_set) || lowercase(method) == "rec"
        x, w, v = _jacpts_rec(n, a, b)       # REC (Recurrence relation)
    elseif lowercase(method) == "gw"
        x, w, v = _jacpts_gw(n, a, b)        # GW  see [1]
    else
        x, w, v = _jacpts_asy(n, a, b)       # HT  see [2]
    end

    # Compute the constant for the weights:
    if lowercase(method) != "gw"
        if n >= 100
            cte1 = _jacpts_ratioOfGammaFunctions(n + a + 1, b)
            cte2 = _jacpts_ratioOfGammaFunctions(n + 1, b)
            C = 2^(a + b + 1) * (cte2 / cte1)
        else
            C = 2^(a + b + 1) * exp(loggamma(n + a + 1) - loggamma(n + a + b + 1) +
                                    loggamma(n + b + 1) - loggamma(n + 1))
        end
        w = C .* w
    end

    # Scale the nodes and quadrature weights:
    x, w = _jacpts_rescale(x, w, interval, a, b)

    # Scale the barycentric weights:
    v = abs.(v)
    v[2:2:end] .= -v[2:2:end]
    v = v ./ maximum(abs.(v))
    return out(x, w, v)
end

function _jacpts_rescale(x, w, interval, a, b)
    if !(interval[1] == -1 && interval[2] == 1)
        c1 = 0.5 * (interval[1] + interval[2])
        c2 = 0.5 * (interval[2] - interval[1])
        w = c2^(a + b + 1) .* w
        x = c1 .+ c2 .* x
    end
    return x, w
end

function _jacpts_ratioOfGammaFunctions(m, delta)
    m = float(m)
    delta = float(delta)
    # Taylor series in expansion
    ds = 0.5 * delta^2 / (m - 1)
    s = ds
    j = 1
    while abs(ds / s) > eps() / 100
        j = j + 1
        ds = -delta * (j - 1) / (j + 1) / (m - 1) * ds
        s = s + ds
    end
    p2 = exp(s) * sqrt(1 + delta / (m - 1)) * (m - 1)^delta
    # Stirling's series:
    return p2 * (_stirling_f(m + delta - 1) / _stirling_f(m - 1))
end

# -------------------- Golub-Welsch --------------------
function _jacpts_gw(n, a, b)
    ab = a + b
    ii = collect(2:n-1)
    abi = 2 .* ii .+ ab
    aa = [(b - a) / (2 + ab);
        (b^2 - a^2) ./ ((abi .- 2) .* abi);
        (b^2 - a^2) / ((2 * n - 2 + ab) * (2 * n + ab))]
    bb = [2 * sqrt((1 + a) * (1 + b) / (ab + 3)) / (ab + 2);
        2 .* sqrt.(ii .* (ii .+ a) .* (ii .+ b) .* (ii .+ ab) ./ (abi .^ 2 .- 1)) ./ abi]
    TT = diagm(1 => bb, 0 => aa, -1 => bb)     # Jacobi matrix.
    x, V = eigen(Symmetric(TT))               # Eigenvalue decomposition.
    w = V[1, :] .^ 2 .* 2^(ab + 1) .* beta(a + 1, b + 1)   # Quadrature weights.
    v = sqrt.(1 .- x .^ 2) .* abs.(V[1, :])                 # Barycentric weights.
    return collect(x), w, v
end

# -------------------- Recurrence + Newton --------------------
function _jacpts_rec(n, a, b)
    x1, ders1 = _jacpts_rec_main(n, a, b, true)   # Nodes and P_n'(x)
    x2, ders2 = _jacpts_rec_main(n, b, a, false)  # Nodes and P_n'(x)
    x = [-x2[end:-1:1]; x1]
    ders = [ders2[end:-1:1]; ders1]
    w = 1 ./ ((1 .- x .^ 2) .* ders .^ 2)         # Quadrature weights
    v = 1 ./ ders                                 # Barycentric weights
    return x, w, v
end

function _jacpts_rec_main(n, a, b, flag)
    r = flag ? collect(cld(n, 2):-1:1) : collect(fld(n, 2):-1:1)
    C = (2 .* r .+ a .- 0.5) .* pi ./ (2 * n + a + b + 1)
    T = C .+ 1 / (2 * n + a + b + 1)^2 .* ((0.25 - a^2) .* cot.(0.5 .* C) .- (0.25 - b^2) .* tan.(0.5 .* C))
    x = cos.(T)
    dx = [Inf]
    l = 0
    while norm(dx, Inf) > sqrt(eps()) / 1000 && l < 10
        l = l + 1
        P, PP = _jacpts_eval_Jac(x, n, a, b)
        dx = -P ./ PP
        x = x .+ dx
    end
    _, PP = _jacpts_eval_Jac(x, n, a, b)
    return x, PP
end

function _jacpts_eval_Jac(x, n, a, b)
    ab = a + b
    P = 0.5 .* (a - b .+ (ab + 2) .* x)
    Pm1 = ones(length(x))
    Pp = fill(0.5 * (ab + 2), length(x))
    Ppm1 = zeros(length(x))
    if n == 0
        P = Pm1
        Pp = Ppm1
    end
    for k in 1:n-1
        A = 2 * (k + 1) * (k + ab + 1) * (2 * k + ab)
        B = (2 * k + ab + 1) * (a^2 - b^2)
        C = (2 * k + ab) * (2 * k + ab + 1) * (2 * k + ab + 2)
        D = 2 * (k + a) * (k + b) * (2 * k + ab + 2)
        Pa1 = ((B .+ C .* x) .* P .- D .* Pm1) ./ A
        Ppa1 = ((B .+ C .* x) .* Pp .+ C .* P .- D .* Ppm1) ./ A
        Pm1 = P
        P = Pa1
        Ppm1 = Pp
        Pp = Ppa1
    end
    return P, Pp
end

# -------------------- Hale-Townsend asymptotics --------------------
function _jacpts_asy(n, a, b)
    if n <= 20     # Use only boundary formula:
        xbdy, wbdy, vbdy = _jacpts_asy2(n, a, b, cld(n, 2))
        xbdy2, wbdy2, vbdy2 = _jacpts_asy2(n, b, a, fld(n, 2))
        x = [-xbdy2[end:-1:1]; xbdy]
        w = [wbdy2[end:-1:1]; wbdy]
        v = [vbdy2[end:-1:1]; vbdy]
        return x, w, v
    end

    # Determine switch between interior and boundary regions:
    nbdy = 10
    bdyidx1 = n-(nbdy-1):n
    bdyidx2 = nbdy:-1:1

    # Interior formula:
    x, w, v = _jacpts_asy1(n, a, b, nbdy)

    # Boundary formula (right):
    xbdy, wbdy, vbdy = _jacpts_asy2(n, a, b, nbdy)
    x[bdyidx1] = xbdy
    w[bdyidx1] = wbdy
    v[bdyidx1] = vbdy

    # Boundary formula (left):
    if a != b
        xbdy, wbdy, vbdy = _jacpts_asy2(n, b, a, nbdy)
    end
    x[bdyidx2] = -xbdy
    w[bdyidx2] = wbdy
    v[bdyidx2] = vbdy
    return x, w, v
end

function _jacpts_asy1(n, a, b, nbdy)
    # Approximate roots via asymptotic formula.
    K = (2 .* collect(n:-1:1) .+ a .- 0.5) .* pi ./ (2 * n + a + b + 1)
    tt = K .+ 1 / (2 * n + a + b + 1)^2 .* ((0.25 - a^2) .* cot.(0.5 .* K) .- (0.25 - b^2) .* tan.(0.5 .* K))

    # First half (x > 0):
    t = tt[tt.<=pi/2]
    mint = t[end-nbdy+1]
    f1 = findfirst(<(mint), t)
    idx = 1:max((f1 === nothing ? 0 : f1) - 1, 1)

    dt = [Inf]
    j = 0
    # Newton iteration
    while norm(dt, Inf) > sqrt(eps()) / 100 && j < 10
        vals, ders = _jacpts_feval_asy1(n, a, b, t, idx, false)  # Evaluate
        dt = vals ./ ders                                       # Newton update
        t = t .+ dt                                             # Next iterate
        j = j + 1
        dt = dt[idx]
    end
    vals, ders = _jacpts_feval_asy1(n, a, b, t, idx, true)      # Once more for luck
    t = t .+ vals ./ ders                                       # Newton update.

    # Store:
    x = cos.(t)
    w = 1 ./ ders .^ 2
    v = (sin.(t) ./ ders)

    # Second half (x < 0):
    a, b = b, a
    t = pi .- tt[1:(n-length(x))]
    mint = t[nbdy]
    f2 = findfirst(>(mint), t)
    idx = max(f2 === nothing ? 0 : f2, 1):length(t)

    dt = [Inf]
    j = 0
    # Newton iteration
    while norm(dt, Inf) > sqrt(eps()) / 100 && j < 10
        vals, ders = _jacpts_feval_asy1(n, a, b, t, idx, false)  # Evaluate.
        dt = vals ./ ders                                       # Newton update.
        t = t .+ dt                                             # Next iterate.
        j = j + 1
        dt = dt[idx]
    end
    vals, ders = _jacpts_feval_asy1(n, a, b, t, idx, true)      # Once more for luck.
    t = t .+ vals ./ ders                                       # Newton update.

    # Store:
    x = [-cos.(t); x]
    w = [1 ./ ders .^ 2; w]
    v = [sin.(t) ./ ders; v]
    return x, w, v
end

function _jacpts_PHI(n, a, b, M)
    j = collect(0:M-2)
    vec_ = (0.5 + a .+ j) .* (0.5 - a .+ j) ./ (j .+ 1) ./ (2 * n + a + b .+ j .+ 2)
    P1 = [1.0; cumprod(vec_)]
    P1[3:4:end] .= -P1[3:4:end]
    P1[4:4:end] .= -P1[4:4:end]
    P2 = eye(M)
    for l in 0:M-1
        jj = collect(0:(M-l-2))
        vv = (0.5 + b .+ jj) .* (0.5 - b .+ jj) ./ (jj .+ 1) ./ (2 * n + a + b .+ jj .+ l .+ 2)
        P2[l+1 .+ (1:length(jj)), l+1] = cumprod(vv)
    end
    return transpose(P1) .* P2
end

function _jacpts_feval_asy1(n, a, b, t, idx, flag)
    # Number of terms in the expansion:
    M = 20
    L = length(t)
    MM = 0:M-1

    # The sine and cosine terms:
    alpha = [(0.5 * (2 * n + a + b + 1 + MM[r])) * t[c] - 0.5 * (a + 0.5) * pi for r in 1:M, c in 1:L]
    cosA = cos.(alpha)
    sinA = sin.(alpha)

    if flag   # Evaluate cos(alpha) using Taylor series.
        k = collect(1:L)
        if idx[1] == 1
            k = reverse(k)
        end
        # Hi-lo computation to squeeze an extra digit in the computation.
        ta = Float64.(Float32.(t))
        tb = t .- ta
        hi = n .* ta
        lo = n .* tb .+ (a + b + 1) * 0.5 .* t
        pia = 3.1415927410125732
        pib = -8.742278000372485e-08   # pib = pi-pia;
        # (Note that pia = double(single(pi)) is not correct to 16 digits.)
        dh = (hi .- (k .- 0.25) .* pia) .+ lo .- 0.5 * a * pia .- (k .- 0.25 .+ 0.5 * a) .* pib
        tmp = zeros(L)
        sgn = 1
        fact = 1.0
        DH = dh
        dh2 = dh .* dh
        for j in 0:20
            dc = sgn .* DH ./ fact
            tmp = tmp .+ dc
            sgn = -sgn
            fact = fact * (2 * j + 3) * (2 * j + 2)
            DH = DH .* dh2
            if norm(dc[idx], Inf) < eps() / 2000
                break
            end
        end
        tmp[2:2:end] .= -tmp[2:2:end]                       # }
        _, loc = mfindmax(abs.(tmp[idx]))                   #  } Fix up the sign.
        tmp = sign(cosA[1, idx[loc]] * tmp[idx[loc]]) .* tmp # }
        cosA[1, :] = tmp
    end

    sinT = repeat(transpose(sin.(t)), M, 1)
    cosT = repeat(transpose(cos.(t)), M, 1)
    cosA2 = cosA .* cosT .+ sinA .* sinT
    sinA2 = sinA .* cosT .- cosA .* sinT

    one = ones(1, L)
    sinT = [one; cumprod(repeat(transpose(0.5 .* csc.(0.5 .* t)), M - 1, 1); dims = 1)]
    cosT = 0.5 .* sec.(0.5 .* t)

    # Pre-compute the coefficients:
    PHI = _jacpts_PHI(n, a, b, M)
    PHI2 = _jacpts_PHI(n - 1, a, b, M)

    S = zeros(L)
    S2 = zeros(L)
    SC = sinT
    for m in 0:M-1
        l = 0:2:m
        phi = PHI[m+1, l.+1]
        dS1 = vec(transpose(phi) * SC[l.+1, :]) .* cosA[m+1, :]
        phi2 = PHI2[m+1, l.+1]
        dS12 = vec(transpose(phi2) * SC[l.+1, :]) .* cosA2[m+1, :]
        l = 1:2:m
        phi = PHI[m+1, l.+1]
        dS2 = vec(transpose(phi) * SC[l.+1, :]) .* sinA[m+1, :]
        phi2 = PHI2[m+1, l.+1]
        dS22 = vec(transpose(phi2) * SC[l.+1, :]) .* sinA2[m+1, :]
        if m > 10 && norm(dS1[idx] .+ dS2[idx], Inf) < eps() / 100
            break
        end
        S = S .+ dS1 .+ dS2
        S2 = S2 .+ dS12 .+ dS22
        SC[1:m+1, :] = SC[1:m+1, :] .* transpose(cosT)
    end

    # Constant out the front:
    dsa = 0.5 * (a^2) / n
    dsb = 0.5 * (b^2) / n
    dsab = 0.25 * (a + b)^2 / n
    ds = dsa + dsb - dsab
    s = ds
    j = 1
    dsold = ds   # to fix a = -b bug.
    while (abs(ds / s) + dsold) > eps() / 10
        dsold = abs(ds / s)
        j = j + 1
        tmp = -(j - 1) / (j + 1) / n
        dsa = tmp * dsa * a
        dsb = tmp * dsb * b
        dsab = 0.5 * tmp * dsab * (a + b)
        ds = dsa + dsb - dsab
        s = s + ds
    end
    p2 = exp(s) * sqrt(2 * pi) * sqrt((n + a) * (n + b) / (2 * n + a + b)) / (2 * n + a + b + 1)
    C = p2 * (_stirling_f(n + a) * _stirling_f(n + b) / _stirling_f(2 * n + a + b)) * 2 / pi
    C2 = C * (a + b + 2 * n) * (a + b + 1 + 2 * n) / (4 * (a + n) * (b + n))

    vals = C .* S
    S2 = C2 .* S2

    # Use relation for derivative:
    ders = (n .* (a - b .- (2 * n + a + b) .* cos.(t)) .* vals .+ 2 * (n + a) * (n + b) .* S2) ./
           (2 * n + a + b) ./ sin.(t)
    # (MATLAB's .^ gives complex results for negative bases; take the real part.)
    denom = 1 ./ real.(mpower.(sin.(t ./ 2), a + 0.5) .* mpower.(cos.(t ./ 2), b + 0.5))
    vals = vals .* denom
    ders = ders .* denom
    return vals, ders
end

function _jacpts_asy2(n, a, b, npts)
    # Use 10 asymptotic terms for the Bessel roots:
    smallK = min(30, npts)
    jk = besselroots(a, min(npts, smallK))
    # Use asymptotic formula for the remaining roots:
    if npts > smallK
        mu = 4 * float(a)^2
        a8 = 8 .* (collect(length(jk)+1:npts) .+ 0.5 * a .- 0.25) .* pi
        jk2 = 0.125 .* a8 .- (mu - 1) ./ a8 .- 4 * (mu - 1) * (7 * mu - 31) / 3 ./ a8 .^ 3 .-
              32 * (mu - 1) * (83 * mu .^ 2 - 982 * mu + 3779) / 15 ./ a8 .^ 5 .-
              64 * (mu - 1) * (6949 * mu^3 - 153855 * mu^2 + 1585743 * mu - 6277237) / 105 ./ a8 .^ 7
        jk = [jk; jk2]
    end
    jk = real.(jk[1:npts])

    # Approximate roots via asymptotic formula: (see Olver 1974)
    rho = n + 0.5 * (a + b + 1)
    phik = jk ./ rho
    t = phik .+ ((a^2 - 0.25) .* (1 .- phik .* cot.(phik)) ./ (2 .* phik) .-
                 0.25 * (a^2 - b^2) .* tan.(0.5 .* phik)) ./ rho^2

    # Only first half (x > 0):
    if any(t .> 1.1 * pi / 2)
        cheb_warn("CHEBFUN:jacpts:asy2:theta", "Theta > pi/2. Result may be inaccurate.")
    end

    # Compute higher terms:
    tB1, A2, tB2, A3 = _jacpts_asy2_higherterms(a, b, t, n)

    feval_asy2 = (t) -> _jacpts_feval_asy2(n, a, b, rho, t, tB1, A2, tB2, A3)

    dt = [Inf]
    j = 0
    # Newton iteration:
    while norm(dt, Inf) > sqrt(eps()) / 200 && j < 10
        vals, ders = feval_asy2(t)    # Evaluate via asymptotic formula.
        dt = vals ./ ders             # Newton update.
        t = t .+ dt                   # Next iterate.
        j = j + 1
    end
    vals, ders = feval_asy2(t)        # Evaluate via asymptotic formula.
    dt = vals ./ ders                 # Newton update
    t = t .+ dt

    # flip:
    t = t[npts:-1:1]
    ders = ders[npts:-1:1]
    # vals = vals(npts:-1:1);

    # Revert to x-space:
    x = cos.(t)
    w = 1 ./ ders .^ 2
    v = sin.(t) ./ ders
    return x, w, v
end

function _jacpts_feval_asy2(n, a, b, rho, t, tB1, A2, tB2, A3)
    # Useful constants:
    rho2 = n + 0.5 * (a + b - 1)
    A = (0.25 - a^2)
    B = (0.25 - b^2)

    # Evaluate the Bessel functions:
    Ja = besselj.(a, rho .* t)
    Jb = besselj.(a + 1, rho .* t)
    Jbb = besselj.(a + 1, rho2 .* t)
    # flag = 1: Using Taylor series of Bessel function.
    Jab = _jacpts_besselTaylor(-t, rho .* t, a)

    # Evaluate functions for recursive definition of coefficients:
    gt = A .* (cot.(t ./ 2) .- (2 ./ t)) .- B .* tan.(t ./ 2)
    gtdx = A .* (2 ./ t .^ 2 .- 0.5 .* csc.(t ./ 2) .^ 2) .- 0.5 * B .* sec.(t ./ 2) .^ 2
    tB0 = 0.25 .* gt
    A10 = a * (A + 3 * B) / 24
    A1 = gtdx ./ 8 .- (1 + 2 * a) / 8 .* gt ./ t .- gt .^ 2 ./ 32 .- A10
    # Higher terms:
    tB1t = tB1(t)
    A2t = A2(t)

    # VALS:
    vals = Ja .+ Jb .* tB0 ./ rho .+ Ja .* A1 ./ rho^2 .+ Jb .* tB1t ./ rho^3 .+ Ja .* A2t ./ rho^4
    # DERS:
    vals2 = Jab .+ Jbb .* tB0 ./ rho2 .+ Jab .* A1 ./ rho2^2 .+ Jbb .* tB1t ./ rho2^3 .+ Jab .* A2t ./ rho2^4

    # Higher terms (not needed for n > 1000).
    tB2t = tB2(t)
    A3t = A3(t)
    vals = vals .+ Jb .* tB2t ./ rho^5 .+ Ja .* A3t ./ rho^6
    vals2 = vals2 .+ Jbb .* tB2t ./ rho2^5 .+ Jab .* A3t ./ rho2^6

    # Constant out the front (Computed accurately!)
    ds = 0.5 * (a^2) / n
    s = ds
    jj = 1
    while abs(ds / s) > eps() / 10
        jj = jj + 1
        ds = -(jj - 1) / (jj + 1) / n * (ds * a)
        s = s + ds
    end
    p2 = exp(s) * sqrt((n + a) / n) * (n / rho)^a
    C = p2 * (_stirling_f(n + a) / _stirling_f(n)) / sqrt(2)

    # Scaling:
    valstmp = C .* vals
    denom = sin.(t ./ 2) .^ (a + 0.5) .* cos.(t ./ 2) .^ (b + 0.5)
    vals = sqrt.(t) .* valstmp ./ denom

    # Relation for derivative:
    C2 = C * n / (n + a) * (rho / rho2)^a
    ders = (n .* (a - b .- (2 * n + a + b) .* cos.(t)) .* valstmp .+ 2 * (n + a) * (n + b) * C2 .* vals2) ./
           (2 * n + a + b)
    ders = ders .* (sqrt.(t) ./ (denom .* sin.(t)))
    return vals, ders
end

# besselj for real order and real argument, with MATLAB's complex result for
# negative arguments and non-integer orders.
function _mbesselj(nu::Real, x::Real)
    if x < 0 && !isinteger(nu)
        return besselj(nu, complex(x))
    end
    return besselj(nu, x)
end

function _jacpts_besselTaylor(t, z, a)
    #BESSELTAYLOR    Accurate evaluation of Bessel function J_A for asy2. (See [2].)
    # BESSELTAYLOR(T, Z, A) evaluates J_A(Z+T) by a Taylor series expansion about Z.
    npts = length(t)
    kmax = min(ceil(Int, abs(log(eps()) / log(norm(t, Inf)))), 30)
    H = [t[i]^k for k in 0:kmax, i in 1:npts]       # (kmax+1) x npts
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
    Ja = zeros(npts)
    for k in 1:npts
        Ja[k] = dot(AA[k, :], H[:, k])
    end
    return Ja
end

function _jacpts_asy2_higherterms(alph, bet, theta, n)
    #ASY2_HIGHERTERMS   Higher-order terms for boundary asymptotic series.
    # Compute the higher order terms in asy2 boundary formula. See [2].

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

    # Make function for output
    tB1f = theta -> bary(theta, tB1, t, v)
    A2f = theta -> bary(theta, A2, t, v)
    tB2f = theta -> bary(theta, tB2, t, v)
    A3f = theta -> bary(theta, A3, t, v)
    return tB1f, A2f, tB2f, A3f
end
