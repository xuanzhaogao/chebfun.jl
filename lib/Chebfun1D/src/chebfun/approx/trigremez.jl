# Port of @chebfun/trigremez.m: best trigonometric polynomial or rational
# approximation (Remez algorithm) for real-valued periodic chebfuns.

"""
    p = trigremez(f, m)
    p, err, status = trigremez(f, m; nargout=3)
    p, q, r, err, status = trigremez(f, m, n; nargout=5)

Port of @chebfun/trigremez.m: the best trigonometric polynomial approximation
of degree `m` to the real chebfun `f` in the infinity norm (Remez algorithm),
or, with `n > 0`, the best trigonometric rational approximation `p/q` of type
(m, n); `r` evaluates `p/q`.  `f` must be continuous and periodic but need not
be in "trig" format.  `err` is the maximum error and `status` an MStruct with
fields `delta` (obtained tolerance), `iter` (number of iterations), `diffx`
(maximum correction in the last reference) and `xk` (last reference).
Options: `"tol"`, TOL; `"maxiter"`, MAXITER; `"display"`, `"iter"`;
`"plotfcns"`, `"error"` (plotting is not available in the Julia port).
With `nargout <= 1` only `p` is returned.

Reference: M. Javed, "Algorithms for trigonometric polynomial and rational
approximation", DPhil thesis, Oxford.
"""
function trigremez(f, varargin...; nargout::Int = 1)
    if isempty(f)
        return f
    end

    normf = norm(f)

    if !isreal(f)
        cheb_error("CHEBFUN:CHEBFUN:trigremez:real",
                   "TRIGREMEZ only supports real-valued functions.")
    end

    if numColumns(f) > 1
        cheb_error("CHEBFUN:CHEBFUN:trigremez:quasi",
                   "TRIGREMEZ does not currently support quasimatrices.")
    end

    if issing(f)
        cheb_error("CHEBFUN:CHEBFUN:trigremez:singularFunction",
                   "TRIGREMEZ does not currently support functions with singularities.")
    end

    if any(isinf, abs.(domain(f)))
        cheb_error("CHEBFUN:CHEBFUN:trigremez:unboundedDomain",
                   "Function must be defined on a bounded domain.")
    end

    if isdelta(f)
        cheb_error("CHEBFUN:CHEBFUN:trigremez:deltaFunctions",
                   "Function must not have any delta functions.")
    end

    # Parse the inputs.
    m, n, N, rational_mode, opts = _trigremez_parseInputs(f, varargin...)

    # Initial values for some parameters.
    iter = 0          # Iteration count.
    delta = normf     # Value for stopping criterion.
    deltamin = Inf    # Minimum error encountered.
    diffx = 1.0       # Maximum correction to trial reference.

    # Map everything to [-pi, pi]:
    dom = f.domain[[1, end]]
    a = dom[1]
    b = dom[end]
    f = newDomain(f, [-pi, pi])

    # Default denominator.
    q = chebfun(1, [-pi, pi], "trig")
    qmin = q

    # Compute the initial reference set used to start the algorithm.
    xk = trigpts(N, [-pi, pi])
    xo = xk

    # Print header for text output display if requested.
    if opts.displayIter
        println("It.     Max(|Error|)       |ErrorRef|      Delta ErrorRef      Delta Ref")
    end

    local p, pmin, errmin, xkmin, err
    # Run the main algorithm.
    while (delta / normf > opts.tol) && (iter < opts.maxIter) && (diffx > 0)
        fk = feval(f, xk)      # Evaluate on the exchange set.

        local r, h
        if rational_mode
            p, q, r, h, xk = _trigremez_computeTrialFunctionRational(fk, xk, m, n, [-pi, pi])
        else
            w = trigBaryWeights(xk)
            # Compute trial function and levelled reference error.
            p, h = _trigremez_computeTrialFunctionPolynomial(fk, xk, w, m, N, [-pi, pi])
        end

        # Perturb exactly-zero values of the levelled error.
        if h == 0
            h = 1e-19
        end

        g = rational_mode ? r : p

        # Update the exchange set using the Remez algorithm with full exchange.
        xk, err, err_handle = _trigremez_exchange(xk, h, 2, f, g, N)

        # If overshoot, recompute with one-point exchange.
        if err / normf > 1e5
            xk, err, err_handle = _trigremez_exchange(xo, h, 1, f, g, N)
        end

        # Update max. correction to trial reference and stopping criterion.
        diffx = maximum(abs.(xo .- xk))
        delta = err - abs(h)

        # Store approximation with minimum norm.
        if delta < deltamin
            pmin = p
            if n > 0
                qmin = q
            end
            errmin = err
            xkmin = xk
            deltamin = delta
        end

        # Display diagnostic information as requested.  (Plotting, opts.plotIter,
        # is not available in the Julia port.)
        if opts.displayIter
            _trigremez_doDisplayIter(iter, err, h, delta, normf, diffx)
        end

        xo = xk
        iter = iter + 1
    end

    # Take best results of all the iterations we ran.
    p = pmin
    q = qmin
    err = errmin
    delta = deltamin

    # Map the points back on the original domain.
    forwardMap = y -> b * (y + pi) / (2 * pi) + a * (pi - y) / (2 * pi)
    xk = forwardMap.(xkmin)

    # Warn the user if we failed to converge.
    if delta / normf > opts.tol
        cheb_warn("CHEBFUN:CHEBFUN:trigremez:convergence",
                  "Remez algorithm did not converge after $(iter) iterations to the tolerance $(num2str(opts.tol)).")
    end

    # Form the outputs.
    status = MStruct(delta = delta / normf, iter = iter, diffx = diffx, xk = xk)

    # Map the approximation back to the original domain.
    p = newDomain(p, [a, b])
    q = newDomain(q, [a, b])

    # Return values.
    nargout <= 1 && return p
    if rational_mode
        pp, qq = p, q
        return (p, q, x -> feval(pp, x) ./ feval(qq, x), err, status)
    else
        return (p, err, status)
    end
end

# ------------------------------------------------------------------ Input parsing.
function _trigremez_parseInputs(f, varargin...)
    args = collect(Any, varargin)
    # Catch m and discard it from the input list.
    m = popfirst!(args)

    # By default, we are assuming polynomial approximation.
    rationalMode = false
    # Check if n is passed for a rational approximation.
    if length(args) >= 1
        n = args[1]
        if n isa Real && !(n isa Bool)
            if n > 0
                rationalMode = true
            end
            popfirst!(args)
        else
            n = 0
        end
    else
        n = 0
    end

    # Validate m and n.
    if m < 0 || n < 0 || m != mround(m) || n != mround(n)
        cheb_error("CHEBFUN:CHEBFUN:trigremez:parseInputs",
                   "Degree of approximation must be a nonnegative integer.")
    end
    m = Int(m)
    n = Int(n)

    # Number of expected equioscillation points.
    N = 2 * (m + n) + 2

    # Default parameters.
    baseTol = 1e-15
    opts = MStruct(tol = baseTol * (N / 2 + 10),  # Relative tolerance for deciding convergence.
                   maxIter = 100,                 # Maximum number of allowable iterations.
                   displayIter = false,           # Print output after each iteration.
                   plotIter = false)              # Plot approximation at each iteration.

    # Parse name-value option pairs.
    for k in 1:2:length(args)
        key = lowercase(String(args[k]))
        if key == "tol"
            opts.tol = args[k+1]
        elseif key == "maxiter"
            opts.maxIter = args[k+1]
        elseif key == "display"
            opts.displayIter = true
        elseif key == "plotfcns"
            opts.plotIter = true
        else
            cheb_error("CHEBFUN:CHEBFUN:trigremez:badInput",
                       "Unrecognized sequence of input parameters.")
        end
    end
    return m, n, N, rationalMode, opts
end

# ------------------------------------- Functions implementing the core part of the algorithm.
function _trigremez_computeTrialFunctionPolynomial(fk, xk, w, m, N, dom)
    # Vector of alternating signs.
    sigma = ones(N)
    sigma[2:2:end] .= -1

    h = (transpose(w) * fk) / (transpose(w) * sigma)   # Levelled reference error.
    pk = (fk - h * sigma)                              # Vals. of r*q in reference.

    # Trial polynomial by interpolation.
    p = chebfun(VecOp(x -> trigBary(x, pk, xk, dom)), dom, 2 * m + 1, "trig")
    return p, h
end

function _trigremez_computeTrialFunctionRational(f_th, th, m, n, dom)
    # Tolerance for neglecting imaginary part.
    imag_tol = 1e-13

    # Default period.
    T = dom[end] - dom[1]

    # Construct interpolation matrices.
    P = zeros(length(th), 2 * m + 1)
    P[:, 1] .= 1
    for j in 1:m
        P[:, 2j] = cos.(2 * j * pi / T .* th)
        P[:, 2j+1] = sin.(2 * j * pi / T .* th)
    end

    Q = zeros(length(th), 2 * n + 1)
    Q[:, 1] .= 1
    for j in 1:n
        Q[:, 2j] = cos.(2 * j * pi / T .* th)
        Q[:, 2j+1] = sin.(2 * j * pi / T .* th)
    end

    N = m + n
    # Solve the resulting generalized eigenvalue problem.
    A = [P -(f_th .* Q)]                               # [P, -F*Q], F = diag(f_th)
    Id = (-1.0) .^ collect(0:2*N+1)                    # I = diag((-1).^(0:2*N+1))
    B = -(Id .* [zeros(size(P)) Q])

    E = eigen(A, B)
    V = E.vectors
    h = E.values

    # Check if there is an eigenvector which gives a pole free solution.
    valid_count = 0
    local p, q, r, hk
    for j in axes(V, 2)
        if isinf(h[j]) || abs(imag(h[j])) > imag_tol
            continue
        end
        a = V[1:2*m+1, j]
        b = V[2*m+2:end, j]
        tmp = (a[2:2:end] .- 1im .* a[3:2:end]) ./ 2
        ac = [reverse(conj.(tmp)); a[1]; tmp]

        tmp = (b[2:2:end] .- 1im .* b[3:2:end]) ./ 2
        bc = [reverse(conj.(tmp)); b[1]; tmp]
        q_tmp = chebfun(bc, dom, "coeffs", "trig")
        roots_q = roots(q_tmp)
        if isempty(roots_q)
            # Trial numerator and denominator.
            q = q_tmp
            p = chebfun(ac, dom, "coeffs", "trig")
            r = p ./ q
            valid_count = valid_count + 1
            hk = h[j]
        end
    end

    if valid_count == 0
        cheb_error("trigremez:computeTrialFunctionRationl", "no pole free approximation found")
    end
    return p, q, r, real(hk), th
end

# Modify an equioscillation reference using the Remez algorithm: one step of
# the Remez algorithm for the best rational trigonometric approximation of the
# chebfun f with the first method (method = 1, exchange one point) or the
# second (method = 2, exchange all reference points).  Returns the new
# reference xk, the supremum norm of the error norme, a function for the
# error and a flag indicating whether there were at least Npts alternating
# extrema of the error.
function _trigremez_exchange(xk, h, method, f, g, Npts)
    # Compute extrema of the error.
    e_num = diff(f - g)
    # Function handle output for evaluating the error.
    err_handle = x -> feval(f, x) - feval(g, x)

    rts = roots(e_num, "nobreaks")
    # Do not include the other end of the domain, since the domain is assumed
    # to be periodic.
    rr = [f.domain[1]; vec(rts)]

    # Select exchange method.
    if method == 1                                 # One-point exchange.
        _, pos = mfindmax(abs.(err_handle(rr)))
        pos = [pos]
    else                                           # Full exchange.
        pos = findall(abs.(err_handle(rr)) .>= abs(h))   # Values above levelled error.
    end

    # Add extrema nearest to those which are candidates for exchange to the
    # existing exchange set.
    xs = [rr[pos]; xk]
    mperm = msortperm(xs)
    r = xs[mperm]
    v = ones(Npts)
    v[2:2:end] .= -1
    er = [err_handle(rr[pos]); v * h]
    er = er[mperm]

    # Delete repeated points.
    repeated = findall(diff(r) .== 0)
    deleteat!(r, repeated)
    deleteat!(er, repeated)

    # Determine points and values to be kept for the reference set.
    s = [r[1]]     # Points to be kept.
    es = [er[1]]   # Values to be kept.
    for i in 2:length(r)
        if (sign(er[i]) == sign(es[end])) && (abs(er[i]) > abs(es[end]))
            # Given adjacent points with the same sign, keep one with largest value.
            s[end] = r[i]
            es[end] = er[i]
        elseif sign(er[i]) != sign(es[end])
            # Keep points which alternate in sign.
            push!(s, r[i])
            push!(es, er[i])
        end
    end

    # Of the points we kept, choose Npts consecutive ones that include the maximum
    # of the error.
    norme, index = mfindmax(abs.(es))
    d = max(index - Npts + 1, 1)
    if Npts <= length(s)
        xk = s[d:d+Npts-1]
        flag = 1
    else
        xk = s
        flag = 0
    end
    return xk, norme, err_handle, flag
end

# Function called when opts.displayIter is set.
function _trigremez_doDisplayIter(iter, err, h, delta, normf, diffx)
    @printf("%d        %5.4e        %5.4e        %5.4e        %5.4e\n",
            iter, err, abs(h), delta / normf, diffx)
end
