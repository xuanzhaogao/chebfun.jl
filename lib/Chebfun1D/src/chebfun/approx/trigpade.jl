# Port of @chebfun/trigpade.m: trigonometric (Fourier) Pade approximation.

"""
    r = trigpade(f, m, n)
    p, q, r, tn_p, td_p, tn_m, td_m = trigpade(f, m, n; nargout=7)

Port of @chebfun/trigpade.m: trigonometric polynomials `p` and `q` of degree
`m` and `n` such that `p/q` is the type (m, n) Fourier-Pade approximation of
the periodic chebfun `f`: the Fourier series of `p/q` coincides with that of
`f` up to the maximum possible order.  `r` evaluates `p/q`.  The four
trigonometric polynomials `tn_p, td_p, tn_m, td_m` satisfy
`p/q = tn_p/td_p + tn_m/td_m`.  As in MATLAB, a single output
(`nargout <= 1`) is the function `r`; otherwise the first `nargout` of
`(p, q, r, tn_p, td_p, tn_m, td_m)` are returned.

References: Baker & Graves-Morris, Pade Approximants (1996); M. Javed, DPhil
thesis, Oxford (2017).
"""
function trigpade(f, m = nothing, n = nothing; nargout::Int = 1)
    if isempty(f)
        return f
    end

    if !isPeriodicTech(f)
        cheb_error("CHEBFUN:CHEBFUN:trigpade:trig",
                   "Input chebfun F must have a periodic representation")
    end
    m = Int(m)
    n = Int(n)

    dom = f.domain[[1, end]]

    # Extract the Fourier coefficients of F:
    coeffs = vec(trigcoeffs(f))
    if isodd(length(coeffs) - 1)
        cheb_error("", "c must have odd length")
    end
    N = div(length(coeffs) - 1, 2)

    # set tolerance:
    tol = 100 * eps() * norm(coeffs, Inf)

    # Handle the trivial case:
    if n == 0
        if m >= N
            p = f
        else
            # (As in MATLAB, the coefficients are passed as values here.)
            p = chebfun(coeffs[N+1-m:N+1+m], dom, "trig")
        end
        q = chebfun(1, dom, "trig")
        r_h = x -> feval(p, x)
        tn_p = p / 2
        tn_m = p / 2
        td_p = q
        td_m = q
    else
        p, q, r_h, tn_p, td_p, tn_m, td_m = _trigpade_trig_pade(coeffs, m, n, N, dom, tol)
    end

    # Form the outputs
    nargout <= 1 && return r_h
    nargout <= 7 || cheb_error("CHEBFUN:CHEBFUN:trigpade:nargout",
                               "Incorrect number of output arguments.")
    return (p, q, r_h, tn_p, td_p, tn_m, td_m)[1:nargout]
end

function _trigpade_trig_pade(coeffs, m, n, N, dom, tol)
    # Make sure that we have sufficiently long Laurent series to avoid
    # indexing issues.
    d = 2 * max(m, n) - N
    if d > 0
        # Pad with zeros if needed:
        coeffs = [zeros(d); coeffs; zeros(d)]
    end

    ap, bp, am, bm = _trigpade_laurent_pade(coeffs, m, n)

    ## Construct the four trigonometric polynomials of Fourier Pade approximation

    # _d is for denominator, _n is for numerator
    # Denominator and numerator for the positive part
    tn_p = chebfun(ap, dom, "coeffs", "trig")
    td_p = chebfun(bp, dom, "coeffs", "trig")

    # denominator and numerator for the negative part
    tn_m = chebfun(am, dom, "coeffs", "trig")
    td_m = chebfun(bm, dom, "coeffs", "trig")

    L = div(max(length(am), length(ap), length(bm), length(bp)) - 1, 2)
    _pad(v) = (k = L - div(length(v) - 1, 2); [zeros(k); v; zeros(k)])
    am = _pad(am)
    bm = _pad(bm)
    ap = _pad(ap)
    bp = _pad(bp)

    if !all([length(am), length(ap), length(bm), length(bp)] .== 2 * L + 1)
        cheb_error("", "all vectors of coefficients should be of same length")
    end

    pk = mconv(ap, bm) + mconv(am, bp)
    qk = mconv(bm, bp)
    # discard small coeffs:
    pk = _trigpade_chop_coeffs(pk, tol)
    qk = _trigpade_chop_coeffs(qk, tol)

    p = chebfun(pk, dom, "coeffs", "trig")
    q = chebfun(qk, dom, "coeffs", "trig")
    p = simplify(p)
    q = simplify(q)
    # Construct the full approximation:
    r_h = t -> feval(p, t) ./ feval(q, t)

    # Discard the imaginary rounding errors:
    if norm(coeffs - conj.(reverse(coeffs)), Inf) < tol
        # The input function is real, check the imaginary part
        # of the approximation
        if norm(imag(p ./ q)) > tol
            cheb_warn("CHEBFUN:CHEBFUN:trigpade:imag", "imaginary part not negligible.")
        else
            p = real(p)
            q = real(q)
            r_h = t -> feval(p, t) ./ feval(q, t)
        end
    end
    return p, q, r_h, tn_p, td_p, tn_m, td_m
end

# Compute the Laurent-Pade approximation from the given Laurent coefficients
# c = [c_{-N}, ..., c_{-1}, c_0, c_1, ..., c_{N}].'  The coefficients ap/bp form
# p+/q+ and am/bm form p-/q- (zero padded, ready for the trig constructor).
function _trigpade_laurent_pade(c, m, n, tol = nothing)
    # Set default tolerance
    if tol === nothing
        tol = 100 * eps() * norm(c, Inf)
    end

    # make sure c is a column vector
    c = vec(c)

    # Middle of the Laurent series, location of c_{-1}
    N = div(length(c) - 1, 2)

    # Handle the special case:
    if n == 0
        bp = [1.0]
        bm = [1.0]
        ap = c[N+1:N+1+m]
        am = c[N+1:-1:N+1-m]
        ap[1] = ap[1] / 2
        am[1] = am[1] / 2
        ap = [zeros(length(ap) - 1); ap]
        am = [zeros(length(am) - 1); am]
        return ap, bp, am, bm
    end

    # Compute one sided Laurent approximation
    ap, bp = _trigpade_laurent_approx(c, m, n, N, tol)
    c_rev = reverse(c)

    if norm(c - conj.(c_rev), Inf) < 10 * tol
        # Function is real, don't solve the same problem again
        am = conj.(ap)
        bm = conj.(bp)
    else
        # Compute the second Laurent approximation
        am, bm = _trigpade_laurent_approx(c_rev, m, n, N, tol)
    end

    # Pad coefficients with zeros
    ap = [zeros(length(ap) - 1); ap]
    bp = [zeros(length(bp) - 1); bp]

    # Pad coefficients with zeros
    am = [zeros(length(am) - 1); am]
    am = reverse(am)
    bm = [zeros(length(bm) - 1); bm]
    bm = reverse(bm)
    return ap, bp, am, bm
end

# Pade approximation of the power series with coefficients c_0, c_1, ...,
# stored in c = [c_{-N}, ..., c_N] (c_k at index k + N + 1).
function _trigpade_laurent_approx(c, m, n, N, tol)
    # Each column has n rows
    col = c[(m+1)+(N+1):(m+n)+(N+1)]

    # Each row has n+1 columns
    row = c[(m+1)+(N+1):-1:(m+1-n)+(N+1)]

    # C is of size n x (n+1)
    C = toeplitz(col, row)

    # It has at least one null vector, which forms the coefficients of the
    # denominator
    b = mnull(C)
    b = b[:, 1]

    # Normalize b, the derivation following Baker and Graves-Morris requires
    # this normalization
    if abs(b[1]) < tol
        cheb_error("CHEBFUN:TRIGPADE:laurent_approx", "denominator zero at the origin detected")
    else
        b = b / b[1]
    end

    # Compute the coefficients of the numerator
    M = max(m, n)
    col = c[0+(N+1):M+(N+1)]
    col = copy(col)
    col[1] = col[1] / 2
    # C is an (M+1) X (M+1) square matrix
    # Note: it is crucial to say toeplitz(col, col) to avoid hermitian
    # formation of the following matrix
    C = toeplitz(col, col)
    C = tril(C)
    # Make sure bb has length M+1
    bb = [b; zeros(M + 1 - length(b))]
    a = C * bb
    return a, b
end

# Discard small coeffs from either end of c using tol, preserving the maximum
# Fourier mode if asymmetric.
function _trigpade_chop_coeffs(c, tol)
    mid = div(length(c) + 1, 2)
    i1 = findfirst(x -> abs(x) > tol, c)
    i2 = findlast(x -> abs(x) > tol, c)
    (i1 === nothing || i2 === nothing) && return c[1:0]
    nm = mid - i1
    np = i2 - mid
    nn = max(nm, np)
    return c[mid-nn:mid+nn]
end
