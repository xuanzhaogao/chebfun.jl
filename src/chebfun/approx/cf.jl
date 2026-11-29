# Port of @chebfun/cf.m: Caratheodory-Fejer approximation.

"""
    p = cf(f, m)
    p, q, r, s = cf(f, m, n=0, M=length(f)-1; nargout=4)

Port of @chebfun/cf.m: type (m, n) rational Caratheodory-Fejer approximant
to the chebfun `f` (which must consist of a single fun, unless `M` is given).
`p` and `q` are the numerator and denominator chebfuns, `r` a function
evaluating `p/q` and `s` the associated CF singular value, an approximation to
the minimax error.  With `M`, only the M-th partial sum of the Chebyshev
expansion of `f` is used.  For polynomial CF approximation, use `n = 0` (or
`nothing`).  All four outputs are computed (as in MATLAB); `nargout <= 1`
returns `p` only, otherwise the tuple `(p, q, r, s)`.

If `f` is a quasimatrix (or array-valued), `p` and `q` are quasimatrices,
`r` is a vector of functions and `s` a vector.

Rational CF approximation can be very ill-conditioned for non-smooth
functions; a warning is given when this is detected.

References: Gutknecht & Trefethen, SIAM J. Numer. Anal. 19 (1982);
Trefethen & Gutknecht, SIAM J. Numer. Anal. 20 (1983).
"""
function cf(f, m, n = 0, M = nothing; nargout::Int = 1)
    # Do polynomial approximation if no denominator degree supplied.
    if n === nothing || (n isa AbstractArray && isempty(n))
        n = 0
    end
    # Use full series expansion of F by default.
    if M === nothing
        M = length(f) - 1
    end
    m = Int(m)
    n = Int(n)
    M = Int(M)

    numCols = numColumns(f)
    if numCols > 1
        if f isa ChebFun
            # Convert array-valued CHEBFUNs to quasimatrices first.
            out = cf(cheb2quasi(f), m, n, M; nargout = 4)
        else
            # Deal with quasimatrices.
            cols = f.columns
            pc = Vector{ChebFun}(undef, numCols)
            qc = Vector{ChebFun}(undef, numCols)
            r = Vector{Any}(undef, numCols)
            s = zeros(1, numCols)
            for k in 1:numCols
                pk, qk, rk, sk = _cf_oneColumn(cols[k], m, n, M)
                pc[k] = pk
                qc[k] = qk
                r[k] = rk
                s[k] = sk
            end
            p = Quasimatrix(pc)
            q = Quasimatrix(qc)
            if cols[1].isTransposed
                p = transpose(p)
                q = transpose(q)
                s = vec(s)
            end
            out = (p, q, r, s)
        end
    else
        out = _cf_oneColumn(f, m, n, M)
    end
    nargout <= 1 && return out[1]
    return out
end

function _cf_oneColumn(f, m, n, M)
    # Check the inputs.
    if any(isinf, domain(f))
        cheb_error("CHEBFUN:CHEBFUN:cf:unboundedDomain",
                   "CF does not work for CHEBFUNs with unbounded domains.")
    end

    if issing(f)
        cheb_error("CHEBFUN:cf:singularFunction",
                   "CF does not support functions with singularities.")
    end

    # (MATLAB's check for multiple funs without M never triggers, since cf
    # always passes M to cfOneColumn.)

    # Form global polynomial approximation if f is only piecewise smooth.
    if length(f.funs) > 1
        f0 = f
        f = chebfun(VecOp(x -> feval(f0, x)), f.domain[[1, end]], M + 1)
    end

    # Trivial case: approximation length exceeds that of the expansion length.
    if m >= M
        p = f
        q = chebfun(1, domain(f))
        r = x -> feval(p, x)
        s = 0.0
        return p, q, r, s
    end

    # Extract the Chebyshev coefficients to be used in computing the approximation.
    a = vec(chebcoeffs(f, length(f)))
    a = a[1:M+1]

    # Deal with complex-valued functions.
    if any(!=(0), imag.(a))
        cheb_warn("CHEBFUN:CHEBFUN:cf:complex",
                  "CF does not work for complex valued functions. Taking real part.")
    end
    a = real.(a)

    # Compute the CF approximation.
    if n == 0
        return _cf_polynomialCF(f, a, m, M)
    else
        return _cf_rationalCF(f, reverse(a), m, n, M)
    end
end

# MATLAB [V, D] = eig(H) for a real symmetric (Hankel) matrix: eigenvalues
# ascending.  (MATLAB uses eigs for matrices larger than 1024; here the full
# symmetric eigensolver is used and, where eigs would return only the k
# largest-magnitude eigenpairs, the result is truncated accordingly.)
function _cf_eigsym(H::AbstractMatrix)
    E = eigen(Symmetric(Matrix{Float64}(H)))
    return E.values, E.vectors
end

# ------------------------------------------------------- Polynomial CF approximation.
function _cf_polynomialCF(f, a, m, M)
    dom = domain(f)

    # Trivial case:  approximation length is the length of the CHEBFUN.
    if m == M - 1
        p = chebfun(a[1:M], dom, "coeffs")
        q = chebfun(1, dom)
        r = x -> feval(p, x)
        s = abs(a[M+1])
        return p, q, r, s
    end

    c = a[m+2:M+1]
    d, V = _cf_eigsym(hankel(c))     # (eigs(hankel(c), 1, 'lm') if length(c) > 1024)

    s, i = findmax(abs.(d))

    u = V[:, i]
    u1 = u[1]
    uu = u[2:(M-m)]

    b = c
    for k in m:-1:-m
        b = [-(transpose(b[1:(M-m-1)]) * uu) / u1; b]
    end
    bb = b[m+1:2*m+1] + [0; b[m:-1:1]]
    pk = a[1:m+1] - bb
    p = chebfun(pk, dom, "coeffs")
    q = chebfun(1, dom)
    r = x -> feval(p, x)
    return p, q, r, s
end

# --------------------------------------------------------- Rational CF approximation.
function _cf_rationalCF(f, a, m, n, M)
    dom = domain(f)

    tolfft = 1e-14    # Relative tolerance.
    maxnfft = 2^17    # Maximum FFT length.

    # Tolerances for detecting ill-conditioning.
    tolCond = 1e13
    tolCondG = 1e3

    # Scaling of T_0 coefficient.
    a = copy(a)
    a[end] = 2 * a[end]

    # Check even / odd symmetries.
    if maximum(abs.(a[end-1:-2:1])) / vscale(f) < eps()     # f is even.
        if !(mod(m, 2) == 1 || mod(n, 2) == 1)
            m = m + 1
        elseif mod(m, 2) == 1 && mod(n, 2) == 1
            n = n - 1
            if n == 0
                return cf(f, m, n, M; nargout = 4)
            end
        end
    elseif maximum(abs.(a[end:-2:1])) / vscale(f) < eps()   # f is odd.
        if mod(m, 2) == 1 && mod(n, 2) == 0
            m = m + 1
        elseif mod(m, 2) == 0 && mod(n, 2) == 1
            n = n - 1
            if n == 0
                return cf(f, m, n, M; nargout = 4)
            end
        end
    end

    # Obtain eigenvalues and block structure.
    s, u, k, l, rflag = _cf_getBlock(a, m, n, M)
    if (k > 0) || (l > 0)
        # f is rational (at least up to machine precision).
        if rflag
            p, q, r = chebpade(f, m - k, n - k; nargout = 3)
            s = eps()
            return p, q, r, s
        end

        nnew = n - k
        s, u, knew, lnew = _cf_getBlock(a, m + l, nnew, M)
        if (knew > 0) || (lnew > 0)
            n = n + l
            s, u, k, l = _cf_getBlock(a, m - k, n, M)
        else
            n = nnew
        end
    end

    # Obtain polynomial q from Laurent coefficients using FFT.
    N = max(2^nextpow2(length(u)), 256)
    ud = mpolyder(reverse(u))
    ud = reverse(ud)

    ac = mfft(conj.(mfft(_approx_pad(ud, N)) ./ mfft(_approx_pad(u, N)))) ./ N
    act = zeros(N)
    while (norm(1 .- act[end-n:end-1] ./ ac[end-n:end-1], Inf) > tolfft) && (N < maxnfft)
        act = ac
        N = 2 * N
        ac = mfft(conj.(mfft(_approx_pad(ud, N)) ./ mfft(_approx_pad(u, N)))) ./ N
    end
    ac = real.(ac)

    b = ones(n + 1)
    for j in 1:n
        b[j+1] = -(transpose(b[1:j]) * ac[end-j:end-1]) / j
    end

    z = _polyroots(b)
    if any(abs.(z) .> 1)
        cheb_warn("CHEBFUN:CHEBFUN:cf:illConditioned",
                  "Ill-conditioning detected. Results may be inaccurate.")
    end

    z = z[abs.(z).<1]
    rho = 1 / maximum(abs.(z))
    z = 0.5 .* (z .+ 1 ./ z)

    # Compute q from the roots for stability reasons.
    qt = newDomain(chebfun(x -> real(prod(x .- z) / prod(-z))), dom)
    q = ChebFun()
    q = defineInterval(q, dom, qt)

    # Compute Chebyshev coefficients of approximation Rt from Laurent coefficients
    # of Blaschke product using FFT.
    v = reverse(u)
    N = max(2^nextpow2(length(u)), 256)

    _cf_blaschke(N) = mfft(exp.(2 * pi * 1im * M .* collect(0:(N-1)) ./ N) .*
                           conj.(mfft(_approx_pad(u, N)) ./ mfft(_approx_pad(v, N)))) ./ N
    ac = _cf_blaschke(N)
    act = zeros(N)

    while (norm(1 .- act[1:(m+1)] ./ ac[1:(m+1)], Inf) > tolfft) &&
          (norm(1 .- act[end-m+1:end] ./ ac[end-m+1:end], Inf) > tolfft) &&
          (N < maxnfft)
        act = ac
        N = 2 * N
        ac = _cf_blaschke(N)
    end

    ac = s .* real.(ac)
    ct = a[end:-1:(end-m)] - ac[1:(m+1)] - [ac[1]; ac[end:-1:(end-m+1)]]
    s = abs(s)

    # Compute numerator polynomial from Chebyshev expansion of 1./q and Rt.  We
    # know the exact ellipse of analyticity for 1./q, so use this knowledge to
    # obtain its Chebyshev coefficients (see line below).
    qRecip = chebfun(VecOp(x -> 1 ./ feval(q, x)), dom,
                     ceil(Int, log(4 / eps() / (rho - 1)) / log(rho)))
    gam = reverse(vec(chebcoeffs(qRecip, length(qRecip))))
    gam = [zeros(max(0, 2 * m + 1 - length(gam))); gam]
    gam = gam[end:-1:end-2*m]
    gam[1] = 2 * gam[1]
    gam = toeplitz(gam)

    # The following steps reduce the Toeplitz system of size 2*m + 1 to a system of
    # size m, and then solve it.  If q has zeros close to the domain, then G is
    # ill-conditioned, and accuracy is lost.
    A = gam[1:m, 1:m]
    B = gam[1:m, m+1]
    C = gam[1:m, end:-1:m+2]
    G = A + C - 2 * (B * B') / gam[1, 1]

    condG = m == 0 ? 0.0 : cond(G)
    if (condG / s > tolCond) && (condG > tolCondG)
        cheb_warn("CHEBFUN:CHEBFUN:cf:illConditioned",
                  "Ill-conditioning detected. Results may be inaccurate.")
    end

    bc = m == 0 ? zeros(0) : G \ (-2 * (B * ct[1] / gam[1, 1] - ct[m+1:-1:2]))
    bc0 = (ct[1] - (m == 0 ? 0.0 : dot(B, bc))) / gam[1, 1]
    bc = [bc0; reverse(bc)]
    p = chebfun(bc, dom, "coeffs")
    r = x -> feval(p, x) ./ feval(q, x)
    return p, q, r, s
end

# Each Hankel matrix corresponds to one diagonal m - n = const in the CF-table;
# when a diagonal intersects a square block, the eigenvalues on the
# intersection are all equal.  k and l tell you how many entries on the
# intersection appear before and after the eigenvalues under consideration.  u
# is the corresponding eigenvector.
function _cf_getBlock(a, m, n, M)
    tol = 1e-14

    if n > M + m + 1
        c = zeros(n - m - M - 1)
        nn = M + m + 1
    else
        c = Float64[]
        nn = n
    end

    c = [c; a[M+1 .- abs.(collect(m-nn+1:M))]]
    d, V = _cf_eigsym(hankel(c))
    i = msortperm(abs.(d); rev = true)
    S = abs.(d)[i]
    if length(c) > 1024
        # (MATLAB: eigs(hankel(c), min(n + 10, length(c)), 'lm').)
        kk = min(n + 10, length(c))
        i = i[1:kk]
        S = S[1:kk]
    end
    s = d[i[n+1]]
    u = V[:, i[n+1]]

    tmp = abs.(S .- abs(s)) .< tol
    k = 0
    l = 0
    while (k < n) && tmp[n-k]
        k = k + 1
    end

    while ((n + l + 2) < length(tmp)) && tmp[n+l+2]
        l = l + 1
    end

    # Flag indicating if the function is actually rational.
    rFlag = (n + l + 2) == length(tmp)
    return s, u, k, l, rFlag
end
