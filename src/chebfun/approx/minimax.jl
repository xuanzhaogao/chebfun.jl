# Port of minimax.m: best polynomial or rational approximation of real valued
# continuous functions (Remez / barycentric rational Remez; supersedes remez).

"""
    p = minimax(f, m)
    p, err, status = minimax(f, m; nargout=3)
    p, q, rh, err, status = minimax(f, m, n; nargout=5)
    ... = minimax(f, [a, b], m[, n], options...)

Port of minimax.m.  `minimax(f, m)` computes the minimax polynomial
approximation of degree `m` to the real function `f` (Remez algorithm); `f`
can be a chebfun, a function, or a simple expression string such as
`"exp(x)"`. Functions and expressions are evaluated pointwise. `minimax(f, m, n)`
computes the minimax rational approximation `p/q` of type (m, n); `p` and `q`
are chebfuns (working with `p/q` may be unstable) and `rh` is a numerically
stable function evaluating `p/q` (barycentric representation).  A domain
`[a, b]` may be given if `f` is not a chebfun (default [-1, 1]).

Options (name, value pairs): `"tol"`, TOL (relative tolerance on the
equioscillation error; default about 1e-12 (polynomial), 1e-4 (rational));
`"display"`, `"iter"`; `"maxiter"`, MAXITER; `"init"`, XK (initial
reference); `"plot"`/`"plotfcns"` (plotting is not available in the Julia
port); and the flag `"silent"`.

`err` is the maximum error and `status` an MStruct with fields `delta`,
`iter`, `diffx`, `xk`, `success` and, in the rational case, `pol` and `zer`
(poles and zeros of the approximant).  With `nargout <= 1` only `p` is
returned; otherwise the full MATLAB output list (polynomial case
`(p, err, status)`, rational case `(p, q, rh, err, status)`).

References: Beckermann, Filip, Nakatsukasa & Trefethen, "Rational minimax
approximation via adaptive barycentric representations" (2017); Pachon &
Trefethen, BIT 49 (2009).
"""
function minimax(f, varargin...; nargout::Int = 1)
    args = collect(Any, varargin)
    local fHandle
    if !(f isa ChebFun)   # check if input is chebfun; if not, look for splitting points
        dom = nothing
        domIndex = 0
        for k in eachindex(args)   # look for domain
            if _approx_isfloat(args[k]) && !(args[k] isa Number) && length(args[k]) == 2
                dom = args[k]
                domIndex = k
            end
        end
        if dom === nothing         # domain not provided, default to [-1,1]
            dom = [-1.0, 1.0]
        else
            deleteat!(args, domIndex)
            dom = Float64.(vec(collect(dom)))
        end
        f0 = f isa AbstractString ? chebfun_str2op(f) : f
        fHandle = x -> _approx_evalF(f0, x)
        f = chebfun(f0, dom, "splitting", "on")
    else                  # f is a chebfun input
        f0 = f
        fHandle = x -> feval(f0, x)
    end

    if !isreal(f)
        cheb_error("CHEBFUN:CHEBFUN:minimax:real", "MINIMAX only supports real valued functions.")
    end

    if numColumns(f) > 1
        cheb_error("CHEBFUN:CHEBFUN:minimax:quasi", "MINIMAX does not currently support quasimatrices.")
    end

    # Parse the inputs.
    m, n, N, rationalMode, polyOutput, symFlag, xk, opts = _minimax_parseInputs(f, args...)

    fdom = f.domain[[1, end]]
    # A degree-zero smooth representation with matching breakpoint values
    # is already the exact minimax approximant.
    if !isempty(f.pointValues) && all(==(first(f.pointValues)), f.pointValues) &&
       all(g -> g isa ClassicFun && g.onefun isa SmoothFun &&
                length(g) == 1 && first(lval(g)) == first(f.pointValues), f.funs)
        nargout <= 1 && return f
        status = MStruct(delta = 0.0, iter = 0, diffx = 0.0, xk = Float64[],
                         success = 1, pol = Float64[], zer = Float64[])
        return polyOutput ? (f, 0.0, status) : (f, chebfun(1, fdom), f, 0.0, status)
    end

    # If m = -1, this means f = odd and input (m,n) = (0,n); return constant 0.
    if m == -1
        q = chebfun(1, fdom)
        p = chebfun(0, fdom)
        out = (p, q, x -> feval(p, x) ./ feval(q, x), norm(f, Inf), nothing)
        return nargout <= 1 ? out[1] : out
    end

    local out
    if _isemptyval(xk)    # no initial reference is given by the user
        # Several initialization attempts are made
        if n == 0         # polynomial case
            # Try Chebyshev points
            xk = chebpts(N + 2, fdom)
            p, _, _, err, status = _minimax_kernel(f, fHandle, m, n, N, rationalMode, xk, opts, 1)
            q = chebfun(1, fdom)
            out = polyOutput ? (p, err, status) : (p, q, p, err, status)
        else              # rational case
            # A first attempt is using CF as an initial guess
            status = MStruct(success = 0)
            try
                xk = _minimax_cfInit(f, fHandle, m, n)
                out = _minimax_kernel(f, fHandle, m, n, N, rationalMode, xk, opts, 1)
                status = out[5]
            catch e
                # (Programming errors are not MATLAB errors: do not hide them.)
                (e isa MethodError || e isa UndefVarError) && rethrow()
                if opts.silentFlag == 0
                    println("CF-based initialization failed, turning to AAA-Lawson...")
                end
                status = MStruct(success = 0)   # CF didn't work
            end

            # If CF doesn't give a satisfactory answer, we try AAA-Lawson
            if status.success == 0
                if opts.silentFlag == 0
                    println("Trying AAA-Lawson-based initialization...")
                end
                xk = _minimax_AAALawsonInit(f, fHandle, m, n)
                out = _minimax_kernel(f, fHandle, m, n, N, rationalMode, xk, opts, 1)
                status = out[5]
            end

            # A final attempt using cumulative distribution functions
            if status.success == 0
                xk = _minimax_cdfInit(f, fHandle, m, n, symFlag, opts, 1)
                out = _minimax_kernel(f, fHandle, m, n, N, rationalMode, xk, opts, 1)
                status = out[5]
            end

            if status.success == 0
                xk = _minimax_cdfInit(f, fHandle, m, n, symFlag, opts, 2)
                out = _minimax_kernel(f, fHandle, m, n, N, rationalMode, xk, opts, 1)
                status = out[5]
            end

            if status.success == 0   # all attempts failed
                cheb_error("CHEBFUN:CHEBFUN:minimax:failure",
                           "MINIMAX failed to produce the best approximant. If the accuracy is close " *
                           "to machine precision, it may be that what you've asked for is unachievable " *
                           "in floating-point arithmetic. In such a case, try reducing the degree to get " *
                           "a clean best approximant.")
            end
        end
    else                  # the user has also given a starting reference
        xk = Float64.(vec(collect(xk)))
        if n == 0
            p, _, _, err, status = _minimax_kernel(f, fHandle, m, n, N, rationalMode, xk, opts, 1)
            q = chebfun(1, fdom)
            out = polyOutput ? (p, err, status) : (p, q, p, err, status)
        else
            out = _minimax_kernel(f, fHandle, m, n, N, rationalMode, xk, opts, 1)
        end
    end
    nargout <= 1 && return out[1]
    return out
end

# MATLAB sum / prod of a vector, accumulated sequentially.
function _minimax_seqsum(v)
    s = zero(eltype(v))
    for x in v
        s += x
    end
    return s
end
function _minimax_seqprod(v)
    s = one(eltype(v))
    for x in v
        s *= x
    end
    return s
end

# ---------------------------------------------------------------------------
# Functions implementing the different initialization strategies

# CF-based initialization
function _minimax_cfInit(f, fHandle, m, n)
    warning_off("all")
    local xk, flag
    try
        if length(f.funs) == 1
            p, q = cf(f, m, n; nargout = 4)
            pqh = x -> feval(p, x) ./ feval(q, x)
            xk, _, _, flag = _minimax_exchange(Float64[], 0, 2, f, fHandle, p, pqh, m + n + 2, n)
        else
            try
                p, q = cf(f, m, n, 50 * (m + n); nargout = 4)
                pqh = x -> feval(p, x) ./ feval(q, x)
                xk, _, _, flag = _minimax_exchange(Float64[], 0, 2, f, fHandle, p, pqh, m + n + 2, n)
            catch e   # an error occurred when calling cf (ignore it)
                (e isa MethodError || e isa UndefVarError) && rethrow()
                flag = 0
            end
        end
    finally
        warning_on("all")
    end

    # If the above procedure failed to produce a reference with enough
    # oscillation points, use polynomial Remez.
    if flag == 0
        _, _, status = minimax(f, m + n; nargout = 3)
        xk = status.xk
    end
    return xk
end

# Initialization via AAA-Lawson; more expensive than CF but less so than CDF
# (which follows if this fails).
function _minimax_AAALawsonInit(f, fHandle, m, n)
    NN = max(10 * max(m, n), mround(Int, 1e5 / max(m, n)))
    dom = domain(f)
    Z = linspace(dom[1], dom[end], NN)
    F = fHandle(Z)
    r, _, _, _, xk = _minimax_aaamn_lawson(F, Z, m, n; nargout = 5)   # 1st AAA-Lawson
    xk = _minimax_findReference(f, fHandle, r, m, n, xk)

    # Iterate twice during which sample points are refined.  This is done to
    # find the nonsmooth parts of the function and sample more densely there.
    for it in 1:2
        num = mround(Int, NN / length(xk))
        Z = Float64[]
        for ii in 1:length(xk)-1
            Z = [Z; linspace(xk[ii], xk[ii+1], num)]   # equispaced sampling between each pair of reference pts
        end
        Z = munique(Z)
        F = feval(f, Z)
        r, _, _, _, xk = _minimax_aaamn_lawson(F, Z, m, n; nargout = 5)   # AAA-Lawson with updated sample pts
        xk = _minimax_findReference(f, fHandle, r, m, n, xk)
    end
    return xk
end

# Cumulative distribution function-based initialization of the rational
# version of the exchange algorithm.
function _minimax_cdfInit(f, fHandle, m, n, symFlag, opts, step)
    newlineCounter = 0
    stepSize = step   # Increase in degree of numerator and/or denominator at each step.
    if symFlag > 0    # Dealing with symmetry (even or odd).
        stepSize = 2 * step
    end
    if opts.silentFlag == 0
        println("Trying CDF-based initialization with step size $(stepSize)...")
    end
    local xk, status

    # The approximation is close to being diagonal; start from an approximation
    # where both the numerator and denominator degrees are decreased by the same
    # value.
    if abs(m - n) <= 2
        minValue = min(m, n)
        minValue = minValue - rem(minValue, stepSize)
        k = div(minValue, stepSize)
        k = k - (3 - step)
        # Starting small degree problem.
        startM = m - stepSize * k
        startN = n - stepSize * k

        # We need an initialization strategy that has a high chance of working
        # without problem for the small degree case; CF is used for now.
        xk = _minimax_cfInit(f, fHandle, startM, startN)
        _, _, _, _, status = _minimax_kernel(f, fHandle, startM, startN, startM + startN, true, xk, opts, 0)
        # If Remez worked on the small degree problem, start increasing the
        # degrees in both the numerator and denominator.
        if status.success == 1
            while startM < m - stepSize && status.success == 1
                startM = startM + stepSize
                startN = startN + stepSize
                newlineCounter = newlineCounter + 1
                if newlineCounter == 10
                    newlineCounter = 0
                    opts.silentFlag == 0 && print("\n")
                end
                opts.silentFlag == 0 && print("($(startM),$(startN)) ")
                # Use the distribution information from the previous reference to
                # construct a starting reference for the new, larger degree problem.
                xk = _minimax_refGen(f, status.xk, startM + startN + 2, symFlag)
                _, _, _, _, status = _minimax_kernel(f, fHandle, startM, startN, startM + startN,
                                                     true, xk, opts, 0)
            end
        end

        if status.success == 1
            xk = _minimax_refGen(f, status.xk, m + n + 2, symFlag)
            opts.silentFlag == 0 && print("($(m),$(n))\n")
        else
            # There was a failure somewhere, use reference from polynomial Remez
            # (might work sometimes).
            if opts.silentFlag == 0
                print("\n")
                println("Initialization failed using CDF with step size $(stepSize)...")
            end
            _, _, status = minimax(f, m + n; nargout = 3)
            xk = status.xk
        end
    else
        # Similar strategy to the diagonal case.
        if m < n
            # Construct the 'corner' instance (m - stepSize*k, n - stepSize*k),
            # where m - stepSize * k will usually be 0 or 1.
            minValue = m - rem(m, stepSize)
            k = div(minValue, stepSize)
            hM = m - stepSize * k
            hN = n - stepSize * k

            # Now decrease the degree only in the denominator.
            hminValue = hN - rem(hN, stepSize)
            hk = div(hminValue, stepSize)
            startN = hN - stepSize * hk
            xk = _minimax_cfInit(f, fHandle, hM, startN)
            _, _, _, _, status = _minimax_kernel(f, fHandle, hM, startN, hM + startN, true, xk, opts, 0)
            # Construct approximations by successively increasing the
            # denominator degree.
            if status.success == 1
                while startN < hN - stepSize && status.success == 1
                    startN = startN + stepSize
                    xk = _minimax_refGen(f, status.xk, hM + startN + 2, 0)
                    newlineCounter = newlineCounter + 1
                    if newlineCounter == 10
                        newlineCounter = 0
                        opts.silentFlag == 0 && print("\n")
                    end
                    opts.silentFlag == 0 && print("($(hM),$(startN)) ")
                    _, _, _, _, status = _minimax_kernel(f, fHandle, hM, startN, hM + startN, true,
                                                         xk, opts, 0)
                end
            end

            if status.success != 1
                _, _, status = minimax(f, hM + hN; nargout = 3)
            end

            # Go to the initial degree by now simultaneously increasing both
            # numerator and denominator degree.
            status = copy(status)
            status.success = 1
            while hM < m - stepSize && status.success == 1
                hM = hM + stepSize
                hN = hN + stepSize
                xk = _minimax_refGen(f, status.xk, hM + hN + 2, symFlag)
                newlineCounter = newlineCounter + 1
                if newlineCounter == 10
                    newlineCounter = 0
                    opts.silentFlag == 0 && print("\n")
                end
                opts.silentFlag == 0 && print("($(hM),$(hN)) ")
                _, _, _, _, status = _minimax_kernel(f, fHandle, hM, hN, hM + hN, true, xk, opts, 0)
            end

            if status.success == 1
                xk = _minimax_refGen(f, status.xk, m + n + 2, 0)
                opts.silentFlag == 0 && print("($(m),$(n))\n")
            else
                if opts.silentFlag == 0
                    print("\n")
                    println("Initialization failed using CDF with step size $(stepSize)")
                end
                _, _, status = minimax(f, m + n; nargout = 3)
                xk = status.xk
            end

        else # m > n
            # Construction of the 'corner' instance by decreasing the degree in
            # both numerator and denominator.
            minValue = n - rem(n, stepSize)
            k = div(minValue, stepSize)
            startM = m - stepSize * k
            startN = n - stepSize * k
            xk = _minimax_cfInit(f, fHandle, startM, startN)
            _, _, _, _, status = _minimax_kernel(f, fHandle, startM, startN, startM + startN, true,
                                                 xk, opts, 0)

            if status.success == 1
                while startM < m - stepSize && status.success == 1
                    startM = startM + stepSize
                    startN = startN + stepSize
                    newlineCounter = newlineCounter + 1
                    if newlineCounter == 10
                        newlineCounter = 0
                        opts.silentFlag == 0 && print("\n")
                    end
                    opts.silentFlag == 0 && print("($(startM),$(startN)) ")
                    xk = _minimax_refGen(f, status.xk, startM + startN + 2, symFlag)
                    _, _, _, _, status = _minimax_kernel(f, fHandle, startM, startN, startM + startN,
                                                         true, xk, opts, 0)
                end
            end

            if status.success == 1
                xk = _minimax_refGen(f, status.xk, m + n + 2, symFlag)
                opts.silentFlag == 0 && print("($(m),$(n))\n")
            else
                if opts.silentFlag == 0
                    print("\n")
                    println("Initialization failed using CDF with step size $(stepSize)")
                end
                _, _, status = minimax(f, m + n; nargout = 3)
                xk = status.xk
            end
        end
    end
    opts.silentFlag == 0 && print("\n")
    return xk
end

# The core function; it should only ever be called with a nonempty initial
# set of xk reference values.  Always returns (p, q, rh, err, status) (the
# MATLAB polynomial-mode output (p, err, status) is (out[1], out[4], out[5])).
function _minimax_kernel(f, fHandle, m, n, N, rationalMode, xk, opts, dialogFlag)
    opts = copy(opts)   # (MATLAB structs are values: changes to opts.tol stay local)
    normf = opts.normf
    dom = opts.dom

    # If m = -1, this means f = odd and input (m,n) = (0,n); return constant 0.
    if m == -1 && dialogFlag == 1
        q = chebfun(1, dom)
        p = chebfun(0, dom)
        return (p, q, x -> feval(p, x) ./ feval(q, x), norm(f, Inf), nothing)
    elseif m == -1
        return (nothing, nothing, nothing, nothing, nothing)
    end

    # With zero denominator degree, the denominator polynomial is trivial.
    q = n == 0 ? chebfun(1, dom) : nothing

    # Initial values for some parameters.
    iter = 0                     # Iteration count.
    delta = max(normf, eps())    # Value for stopping criterion.
    deltamin = Inf               # Minimum error encountered.
    diffx = 1.0                  # Maximum correction to trial reference

    xo = xk

    # Print header for text output display if requested.
    if opts.displayIter && dialogFlag == 1
        println("It.   Max(|Error|)     |ErrorRef|    Delta ErrorRef    Delta Ref     m  n")
    end

    err = normf
    # Initialise the levelled error such that one iteration always executes
    h = 2 * err + 1
    interpSuccess = 1
    p = nothing
    rh = nothing
    local pmin, errmin, xkmin, err_handle
    tk = nothing
    alpha = nothing
    beta = nothing
    # Run the main algorithm.
    while (abs(abs(h) - abs(err)) / abs(err) > opts.tol) &&
          (iter < opts.maxIter) && (diffx > 0) && interpSuccess == 1
        hpre = h
        # Approximation error is at the level of machine precision, stop.
        if abs(abs(h) - abs(err)) / normf < 1e-14
            break
        end
        # Compute trial function and levelled reference error.
        if n == 0
            fk = fHandle(xk)        # Evaluate on the exchange set.
            w = baryWeights(xk)     # Barycentric weights for exchange set.
            p, h = _minimax_computeTrialFunctionPolynomial(fk, xk, w, m, N, dom)

            # Perturb exactly-zero values of the levelled error.
            if h == 0
                h = 1e-19
            end

            rh = x -> 0
            # Update the exchange set using the Remez algorithm with full
            # exchange rule.
            xk, err, err_handle, _ = _minimax_exchange(xk, h, 2, f, fHandle, p, rh, N + 2, n)

            # If overshoot, recompute with one-point exchange rule.
            if err / normf > 1e5
                xk, err, err_handle, _ = _minimax_exchange(xo, h, 1, f, fHandle, p, rh, N + 2, n)
            end

            # Update max. correction to trial reference and stopping criterion.
            diffx = maximum(abs.(xo .- xk))
            delta = err - abs(h)

            # Store approximation with minimum norm.
            if delta < deltamin
                pmin = p
                errmin = err
                xkmin = xk
                deltamin = delta
            end
        else
            err = Inf
            p, q, rh, h, interpSuccess, tk, alpha, beta =
                _minimax_computeTrialFunctionRational(f, fHandle, xk, m, n, hpre,
                                                      dialogFlag, opts.silentFlag)

            # Perturb exactly-zero values of the levelled error.
            if h == 0
                h = 1e-19
            end

            if interpSuccess == 1
                xk, err, err_handle, _ = _minimax_exchange(xk, h, 2, f, fHandle, p, rh, N + 2, n)
                diffx = maximum(abs.(xo .- xk))
                delta = err - abs(h)

                if opts.tol * norm(err_handle(xk), Inf) < normf * 1e-14
                    # Relative tolerance below machine precision, make it reasonable.
                    opts.tol = normf * 1e-13 / norm(err_handle(xk), Inf)
                    opts.tol = min(opts.tol, 0.1)
                end
            end
        end

        # Display diagnostic information as requested.  (opts.plotIter: plotting
        # is not available in the Julia port.)
        if opts.displayIter && dialogFlag == 1
            _minimax_doDisplayIter(iter, err, h, delta, normf, diffx, m, n)
        end

        xo = xk
        iter = iter + 1
    end

    if n == 0
        # Take best results of all the iterations we ran.
        p = pmin
        err = errmin
        xk = xkmin
        delta = deltamin
    end

    # Warn the user if we failed to converge.
    if abs(abs(h) - abs(err)) / abs(err) > opts.tol &&
       abs(abs(h) - abs(err)) / normf >= 1e-14 && dialogFlag == 1 && interpSuccess == 1
        cheb_warn("CHEBFUN:CHEBFUN:minimax:convergence",
                  "minimax algorithm did not converge after $(iter) iterations to the tolerance $(num2str(opts.tol)).")
    end

    # Form the outputs.
    status = MStruct(delta = delta / normf, iter = iter, diffx = diffx, xk = xk,
                     success = interpSuccess)
    # Compute the poles and zeros in case of a rational approximation
    if status.success == 1 && dialogFlag == 1 && rationalMode
        status.zer, status.pol = _minimax_pzeros(tk, alpha, beta, rh, m, n, dom)
    else
        status.zer = Float64[]
        status.pol = Float64[]
    end

    if p !== nothing
        p = simplify(p)
    end
    return (p, q, rh, err, status)
end

# ---------------------------------------------------------------------------
# Input parsing.

function _minimax_parseInputs(f, varargin...)
    args = collect(Any, varargin)
    nargin = 1 + length(args)
    opts = MStruct(silentFlag = 0)
    isSilent = 0
    for k in eachindex(args)
        if (args[k] isa AbstractString || args[k] isa Symbol) && lowercase(String(args[k])) == "silent"
            opts.silentFlag = k
            isSilent = 1
        end
    end

    if opts.silentFlag != 0
        deleteat!(args, opts.silentFlag)
    end

    # Detect polynomial / rational approximation type and parse degrees.
    polyOutput = true
    local m, n, symFlag, rationalMode
    if mod(nargin - isSilent, 2) == 0   # Even number of inputs --> polynomial case.
        m = Int(args[1])
        n = 0
        rationalMode = false
        symFlag = 0
        args = args[2:end]
    else                                # Odd number of inputs --> rational case.
        polyOutput = false
        m, n, symFlag = _minimax_adjustDegreesForSymmetries(f, Int(args[1]), Int(args[2]))
        rationalMode = n != 0
        args = args[3:end]
    end

    N = m + n

    # Parse name-value option pairs.
    if rationalMode
        opts.tol = 1e-4                               # Relative tolerance for deciding convergence.
        opts.maxIter = 10 + mround(Int, max(m, n) / 2)   # Maximum number of allowable iterations.
    else
        opts.tol = 1e-14 * (N^2 + 10)   # Polynomial case is much more robust.
        opts.maxIter = 30               # Maximum number of allowable iterations.
    end

    opts.displayIter = false    # Print output after each iteration.
    opts.plotIter = false       # Plot approximation at each iteration.
    opts.dom = f.domain[[1, end]]
    opts.normf = norm(f)
    xk = nothing

    for k in 1:2:length(args)
        key = args[k] isa Union{AbstractString,Symbol} ? lowercase(String(args[k])) : ""
        if key == "tol"
            opts.tol = args[k+1]
        elseif key == "maxiter"
            opts.maxIter = args[k+1]
        elseif key == "display"
            opts.displayIter = true
        elseif key == "plotfcns"
            opts.plotIter = true
        elseif key == "plot"
            opts.plotIter = true
        elseif key == "init"
            xk = args[k+1]
        else
            cheb_error("CHEBFUN:CHEBFUN:minimax:badInput",
                       "Unrecognized sequence of input parameters.")
        end
    end
    return m, n, N, rationalMode, polyOutput, symFlag, xk, opts
end

# Adjust rational approximation degrees to account for function symmetries:
# for even or odd functions the Walsh table is covered with 2x2 blocks (as in
# van Deun and Trefethen's CF code).
function _minimax_adjustDegreesForSymmetries(f, m, n)
    # Sample piecewise-smooth CHEBFUNs.
    if (length(f.funs) > 1) || (length(f) > 128)
        f0 = f
        f = chebfun(VecOp(x -> feval(f0, x)), f.domain[[1, end]], 128)
    end

    # Assume no symmetry at the outset.
    symFlag = 0
    # Compute the Chebyshev coefficients.
    c = copy(vec(chebcoeffs(f, length(f))))
    c[1] = 2 * c[1]

    # Check for symmetries and reduce degrees accordingly.
    _maxabs(v) = isempty(v) ? NaN : mmaximum(abs.(v))   # (MATLAB: max([]) = [] is false)
    if _maxabs(c[2:2:end]) / vscale(f) < eps()       # f is even.
        symFlag = 1
        if mod(m, 2) == 1
            m = max(m - 1, 0)
        end
        if mod(n, 2) == 1
            n = max(n - 1, 0)
        end
    elseif _maxabs(c[1:2:end]) / vscale(f) < eps()   # f is odd.
        symFlag = 2
        if mod(m, 2) == 0
            m = m - 1
        end
        if mod(n, 2) == 1
            n = n - 1
        end
    end
    return m, n, symFlag
end

function _minimax_computeTrialFunctionPolynomial(fk, xk, w, m, N, dom)
    # Vector of alternating signs.
    sigma = ones(N + 2)
    sigma[2:2:end] .= -1

    h = (transpose(w) * fk) / (transpose(w) * sigma)   # Levelled reference error.
    pk = (fk - h * sigma)                              # Vals. of r*q in reference.

    # Trial polynomial.
    p = chebfun(VecOp(x -> bary(x, pk, xk, w)), dom, m + 1)
    return p, h
end

# Finds a rational approximation to f at an iteration of the Remez algorithm,
# using a barycentric representation for improved numerical stability.
# f: function; xk: approximate reference points; (m, n): type; hpre: levelled
# error at the previous iteration.
function _minimax_computeTrialFunctionRational(f, fHandle, xk, m, n, hpre, dialogFlag, silentFlag)
    # The function values at the current reference points
    fk = fHandle(xk)
    K = length(xk)
    # Take barycentric support points to be alternating values of two
    # reference points
    xsupport = xk[2:2:end]
    xsuppind = collect(2:2:K)
    xadd = xk[1:2:end]
    xother = xadd
    xotherind = collect(1:2:K)

    if m != n   # need to add more support points
        xadd = xother
        # take Leja points from the remaining ref pts and add
        xadd, _ = _minimax_leja(xadd, 1, length(xadd))
        xsupport = [xsupport; xadd[1:max(m, n)+1-length(xsupport)]]
        xother = Float64[]
        xotherind = Int[]
        xsuppind = Int[]
        for ii in 1:K   # keep indices for later use
            if !(xk[ii] in xsupport)
                push!(xother, xk[ii])
                push!(xotherind, ii)
            else
                push!(xsuppind, ii)
            end
        end
    end
    xsupport = sort(xsupport)
    L = length(xsupport)

    Qmn = nothing
    Qmnall = nothing
    if m != n
        # projection matrices that force coefficients to lie in null space of
        # Vandermonde matrix
        Qmn = _minimax_orthspace(xsupport, abs(m - n), ones(L))
        Fq = qr(Qmn)
        Qmnall = Fq.Q * Matrix{eltype(Fq.factors)}(I, L, L)   # [Qmnall, ~] = qr(Qmn) (full)
    end

    C = 1 ./ (xk .- transpose(xsupport))   # Cauchy matrix

    # form matrix Cstar = sqrt(|Delta|)*C
    # Cstar(ii,jj) = |wt(xi)/sqrt(wx'(xi))|/(xi-tj)
    Xkdiff = abs.(xk .- transpose(xk))
    for i in 1:K
        Xkdiff[i, i] = 1                    # inf to 0
    end
    Xtdiff = abs.(xother .- transpose(xsupport))
    ST = sum(log.(transpose(Xtdiff)); dims = 1)
    SX = sum(log.(Xkdiff); dims = 1)
    VV = exp.(transpose(ST) .- 0.5 .* transpose(SX[:, xotherind]))
    VV = VV * ones(1, L)
    Div = xother .- transpose(xsupport)
    C1 = VV ./ Div   # odd columns of Cstar

    # diag elements Cstar(ii,jj) = |wt(xi)/sqrt(wx'(xi))|/(xi-tj)
    Xtdiff = abs.(xsupport .- transpose(xsupport))
    for i in 1:L
        Xtdiff[i, i] = 1
    end
    ST = sum(log.(transpose(Xtdiff)); dims = 1)
    SX = sum(log.(Xkdiff); dims = 1)
    C2 = diagm(vec(exp.(transpose(ST) .- 0.5 .* transpose(SX[:, xsuppind]))))
    Cstar = zeros(K, L)
    Cstar[xsuppind, :] = C2
    Cstar[xotherind, :] = C1

    # prepare QR factorizations; these lead to a symmetric eigenproblem.  We
    # need to be careful how to do QR as rows have large dynamical range
    # (though orthogonal columns when m=n): Householder QR with row sorting.
    nrm = [norm(view(Cstar, ii, :)) for ii in 1:K]
    ix = msortperm(nrm; rev = true)
    ixx = zeros(Int, K)
    ixx[ix] = 1:K
    local Q, R, Qall, Rall, Qpart, Rpart
    if m == n
        Q, R = _minimax_qr0(Cstar[ix, :])
        Q = Q[ixx, :]
    elseif m > n
        Q, R = _minimax_qr0(Cstar[ix, :] * Qmn)
        Qall, Rall = _minimax_qr0(Cstar[ix, :] * Qmnall)
        Q = Q[ixx, :]
        Qall = Qall[ixx, :]
    else # m<n
        Q, R = _minimax_qr0(Cstar[ix, :])
        Qpart, Rpart = _minimax_qr0(Cstar[ix, :] * Qmn)
        Q = Q[ixx, :]
        Qpart = Qpart[ixx, :]
    end

    S = (-1.0) .^ collect(0:K-1)    # S = diag((-1).^(0:length(xk)-1))

    QSQ = (Q' .* transpose(S .* fk)) * Q   # Q'*S*diag(fk)*Q
    QSQ = (QSQ + QSQ') / 2                  # force symmetry as it's supposed to be

    # key operation; this forces (F+hsigma)N=D, where N/D is rational
    # approximant.  The eigenvector VR containing the coefficients for
    # D(x)= sum_i VR_{i}/(x-xsupport_{i}).
    d, VR = _minimax_eigsym(-QSQ)           # symmetric eigenproblem
    beta = UpperTriangular(R) \ VR          # Denominator coefficients in barycentric form

    # obtain alpha (the Numerator coefficients in bary form) from beta
    alpha = _minimax_alpha(m, n, Q, R, fk, VR, Qmn, Qmnall,
                           m > n ? Qall : nothing, m > n ? Rall : nothing,
                           m < n ? Qpart : nothing, m < n ? Rpart : nothing)
    vt = [alpha; beta]

    # Among the n+1 eigenvalues, only one can be the solution. The correct one
    # needs to have no sign changes in the denominator polynomial
    # D(x)*node(x), where node(x) = prod(x-xsupport).
    bet = m <= n ? vt[m+2:end, :] : Qmn * vt[m+2:end, :]
    Dvals = C * bet

    xs1 = xsupport
    node = z -> _minimax_seqprod(z .- xs1)   # needed to check sign
    nodevec = [node(xo) for xo in xother]    # values of node polynomial
    # Find position without sign changes in D*node.  Evaluate this separately
    # for xsupport and xother.  Ignore ones with too small Dvals.
    checksign = zeros(K, size(bet, 2))
    # sign at supp pts
    checksign[1:L, :] = ((-1.0) .^ collect(max(m, n):max(m, n)+L-1)) .* bet
    # sign at other pts
    signs = sign.(nodevec .* Dvals[xotherind, :])
    checksign[L+1:end, :] = signs
    pos = findall((abs.(vec(sum(sign.(checksign); dims = 1))) .== m + n + 2) .&
                  (vec(sum(abs.(Dvals); dims = 1)) .> 1e-7))

    if isempty(pos)   # Unfortunately, no solution with same signs.  Try old remez.

        # Take barycentric support points to be alternating values of two
        # reference points
        xsupport = (xk[1:2:end-1] + xk[2:2:end]) / 2
        xadd = (xk[2:2:end-1] + xk[3:2:end]) / 2   # when m~=n, we need more support points

        if !(f.domain[1] in xk)     # if endpoints aren't included, add them
            xadd = [(f.domain[1] + xk[1]) / 2; xadd]
        end
        if !(f.domain[end] in xk)
            xadd = [(f.domain[end] + xk[end]) / 2; xadd]
        end
        num = abs(max(m, n) + 1 - length(xsupport))
        xadd, _ = _minimax_leja(xadd, 1, num)   # take Leja points from the remaining ref pts

        if m != n
            # add any lacking supp pts
            xsupport = [xsupport; xadd[1:max(m, n)+1-length(xsupport)]]
        end
        xsupport = sort(xsupport)

        C = 1 ./ (xk .- transpose(xsupport))

        # find Delta diag matrix (in a way that avoids underflow, overflow)
        Delta = zeros(K)
        for ii in 1:K
            Delta[ii] = -exp(2 * log(abs(_minimax_seqprod(xk[ii] .- xsupport))) -
                             _minimax_seqsum(log.(abs.(xk[ii] .- xk[[1:ii-1; ii+1:K]]))))
        end
        sD = sqrt.(abs.(Delta))

        # (DD = eye(size(C,2)): no scaling.)

        # prepare QR factorizations; these lead to symmetric eigenproblem
        if m == n
            Q, R = _minimax_qr0(sD .* C)
        elseif m > n
            Q, R = _minimax_qr0((sD .* C) * Qmn)
            Qall, Rall = _minimax_qr0((sD .* C) * Qmnall)
        else # m<n
            Q, R = _minimax_qr0(sD .* C)
            Qpart, Rpart = _minimax_qr0((sD .* C) * Qmn)
        end

        S = (-1.0) .^ collect(0:K-1)

        QSQ = (Q' .* transpose(S .* fk)) * Q
        QSQ = (QSQ + QSQ') / 2   # force symmetry as it's supposed to be

        d, VR = _minimax_eigsym(-QSQ)    # symmetric eigenproblem
        beta = UpperTriangular(R) \ VR   # Denominator coefficients in barycentric form

        alpha = _minimax_alpha(m, n, Q, R, fk, VR, Qmn, Qmnall,
                               m > n ? Qall : nothing, m > n ? Rall : nothing,
                               m < n ? Qpart : nothing, m < n ? Rpart : nothing)
        vt = [alpha; beta]

        if m <= n   # values of D at xk
            Dvals = C[:, 1:n+1] * vt[m+2:end, :]
        else
            Dvals = C * (Qmn * vt[m+2:end, :])
        end
        xs2 = xsupport
        node = z -> _minimax_seqprod(z .- xs2)   # needed to check sign

        nodevec = [node(x) for x in xk]
        # Find position without sign changes in D*node.
        pos = findall((abs.(vec(sum(sign.(nodevec .* Dvals); dims = 1))) .== m + n + 2) .&
                      (vec(sum(abs.(Dvals); dims = 1)) .> 1e-4))

        if isempty(pos)   # still no solution, give up
            if dialogFlag == 1 && silentFlag == 0
                println("Trial interpolant too far from optimal...")
            end
            return (nothing, nothing, nothing, 1e-19, 0, nothing, nothing, nothing)
        elseif length(pos) > 1   # more than one solution with no sign changes...
            _, ixm = mfindmin(abs(hpre) .- abs.(d[pos]))
            pos = [pos[ixm]]
        end
    end

    if length(pos) > 1
        # (MATLAB continues with matrix-valued h = -d(pos,pos), which fails in
        # the exchange step with an array-size error.)
        cheb_error("CHEBFUN:CHEBFUN:minimax:multipleSolutions",
                   "Several trial solutions without sign changes (matrix-valued levelled error).")
    end
    pos = pos[1]

    h = -d[pos]   # levelled reference error.

    # coefficients for barycentric representations
    wD = m <= n ? vt[m+2:end, pos] : Qmn * vt[m+2:end, pos]
    wN = m >= n ? vt[1:m+1, pos] : Qmn * vt[1:m+1, pos]

    xs = xsupport
    Dh = x -> begin   # form function handle rh = N/D
        s = zero(x)
        for ii in eachindex(xs)
            s = s .+ wD[ii] ./ (x .- xs[ii])
        end
        -s            # flip back sign
    end
    Nh = x -> begin
        s = zero(x)
        for ii in eachindex(xs)
            s = s .+ wN[ii] ./ (x .- xs[ii])
        end
        s
    end

    rh = zz -> _minimax_reval(zz, xs, Nh, Dh, wN, wD)

    interpSuccess = 1   # declare success

    # Form chebfuns of p and q (note: could be numerically unstable, but
    # provided for convenience).  Find values of node polynomial at Chebyshev
    # points.
    local p, q
    if dialogFlag == 1
        fdom = f.domain[[1, end]]
        x = chebpts(m + n + 1, fdom)
        nodex = [node(xi) for xi in x]
        qvals = nodex .* Dh(x)   # Values of p and q at Chebyshev points
        pvals = nodex .* Nh(x)
        # If certain Chebyshev points map to support points, inf values will
        # get propagated, so we need to handle them separately
        for ii in eachindex(xs)
            for jj in eachindex(x)
                if x[jj] == xs[ii]
                    nodei = 1.0
                    for kk in eachindex(xs)
                        if !(kk == ii)
                            nodei = nodei * (x[jj] - xs[kk])
                        end
                    end
                    qvals[jj] = -nodei * wD[ii]
                    pvals[jj] = nodei * wN[ii]
                end
            end
        end

        p = chebfun(pvals, fdom)
        q = chebfun(qvals, fdom)
        p = simplify(p)
        q = simplify(q)
    else
        p = nothing
        q = nothing
    end
    return (p, q, rh, h, interpSuccess, xs, wN, wD)
end

# alpha (numerator coefficients in barycentric form) from the eigenvectors VR.
function _minimax_alpha(m, n, Q, R, fk, VR, Qmn, Qmnall, Qall, Rall, Qpart, Rpart)
    if m == n
        return UpperTriangular(R) \ ((((-Q') .* transpose(fk)) * Q) * VR)    # R\(-Q'*diag(fk)*Q*VR)
    elseif m > n
        return Qmnall * (UpperTriangular(Rall) \ (((Qall' .* transpose(-fk)) * Q) * VR))
    else # m<n
        return UpperTriangular(Rpart) \ (((Qpart' .* transpose(-fk)) * Q) * VR)
    end
end

# MATLAB [Q, R] = qr(A, 0) (economy size).
function _minimax_qr0(A::AbstractMatrix)
    F = qr(A)
    return Matrix(F.Q), Matrix(F.R)
end

# MATLAB [V, D] = eig(A) for an exactly symmetric A: eigenvalues ascending.
function _minimax_eigsym(A::AbstractMatrix)
    E = eigen(Symmetric(A))
    return E.values, E.vectors
end

function _minimax_reval(zz, xsupport, N, D, wN, wD)
    scalar = zz isa Number
    zv = scalar ? [zz] : vec(zz)
    r = N(zv) ./ D(zv)
    T = eltype(r)
    r = Vector{T}(r)
    ii = findall(isnan, r)
    for jj in eachindex(ii)
        k = ii[jj]
        if isnan(zv[k]) || !any(zv[k] .== xsupport)
            # r(NaN) = NaN is fine.  The second case may happen if
            # r(zv(ii)) = 0/0 at some point.
        else
            # Clean up values NaN = inf/inf at support points.  Find the
            # corresponding node and set entry to correct value:
            pos = findfirst(==(zv[k]), xsupport)
            r[k] = -wN[pos] / wD[pos]
        end
    end
    scalar && return r[1]
    return reshape(r, size(zz))
end

# put NPTS from X in a Leja sequence starting from x(startIndex)
function _minimax_leja(x, startIndex, nPts)
    n = length(x)
    p = zeros(n)
    np = max(nPts, 1)   # (MATLAB grows the outputs when nPts = 0)
    pos = zeros(Int, np)
    xx = zeros(np)
    xx[1] = x[startIndex]
    pos[1] = startIndex

    for j in 2:nPts
        # we want to pick the jth point now:
        for i in 1:n
            p[i] = _minimax_seqsum(log.(abs.(x[i] .- xx[1:j-1])))   # no overflow
        end
        _, pos[j] = mfindmax(p)
        xx[j] = x[pos[j]]
    end
    return xx, pos
end

# Modify an equioscillation reference using the Remez algorithm: one step of
# the Remez algorithm for the best rational approximation of the chebfun f
# with the first method (method = 1: exchange only one point) or the second
# (method = 2: exchange all the reference points).  xk is the reference, h
# the levelled error, p the numerator, rh a function, Npts the required
# number of alternation points and n the denominator degree.  Returns the
# modified reference, the supremum norm of the error, a function for the
# error and a flag indicating whether there were at least N+2 alternating
# extrema of the error (flag = 1) or not (0).
function _minimax_exchange(xk, h, method, f, fHandle, p, rh, Npts, n)
    # Compute extrema of the error.
    if n == 0   # polynomial case
        # Function handle output for evaluating the error.
        rh = x -> feval(p, x)
        rr = _minimax_findExtrema(f, fHandle, rh, xk)
        err_handle = x -> fHandle(x) - feval(p, x)
    else        # Rational case.
        rr = _minimax_findExtrema(f, fHandle, rh, xk)
        err_handle = x -> fHandle(x) - rh(x)
    end

    # Select exchange method.
    if method == 1                                   # One-point exchange.
        _, pos = mfindmax(abs.(err_handle(rr)))
        pos = [pos]
    else                                             # Full exchange.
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

    # Of the points we kept, choose n + 2 consecutive ones that include the
    # maximum of the error.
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

# Finds all the local maxima and minima of f - rh; xk is the present
# reference and rh a function for p/q.
function _minimax_findExtrema(f, fHandle, rh, xk)
    err_handle = x -> fHandle(x) - rh(x)

    doms = munique([f.domain; xk])

    local rts
    # Initial trial
    if isempty(xk)
        sample_points = linspace(f.domain[1], f.domain[end], 5000)
        scale_of_error = norm(err_handle(sample_points), Inf)
        relTol = 1e-15 * (vscale(f) / scale_of_error)
        warning_off("all")
        local ek
        try
            ek = chebfun(VecOp(x -> err_handle(x)), f.domain, "eps", relTol, "splitting", "on")
        finally
            warning_on("all")
        end
        rts = roots(diff(ek), "nobreaks")
    else
        nn = 2^3   # sampling pts in each subinterval (try low number first)
        mid = (doms[1:end-1] + doms[2:end]) / 2   # midpoints
        rad = (doms[2:end] - doms[1:end-1]) / 2   # radius
        xx = ones(nn + 1) * transpose(mid) + cos.(pi .* collect(nn:-1:0) ./ nn) * transpose(rad)   # sample matrix
        valerr = feval(f, xx) - rh(xx)
        rts = Float64[]
        for k in 1:length(doms)-1
            rnow = _minimax_rootsdiff(valerr[:, k], [doms[k], doms[k+1]], err_handle)
            append!(rts, rnow)   # update reference points
        end
    end

    # Append end points of the domain.
    rts = munique([f.domain; vec(rts)])
    return sort(rts)
end

# ---------------------------------------------------------------------------
# Find extrema of error function in AAA-Lawson
# f: function; r: rational approximant; (m,n): type; z: barycentric support
# points.  Output: reference points xk.
function _minimax_findReference(f, fHandle, r, m, n, z)
    # Find extrema points as usual.
    xk = _minimax_findExtrema(f, fHandle, r, sort(real.(z)))

    # Deal with length(xk) not equal to the desired m+n+2.
    if length(xk) > m + n + 2   # Reduce reference pts because too many found.
        xkdiff = diff(xk)
        ix = msortperm(xkdiff; rev = true)   # Take those with largest gaps.
        xk = [xk[1]; xk[1 .+ ix[1:m+n+1]]]
        xk = sort(xk)
    elseif length(xk) < m + n + 2   # Increase # of reference pts if too few found.
        xkdiff = diff(xk)
        add = m + n + 2 - length(xk)   # We need to add this many reference points.
        # Take those with largest gaps and fill midpoints.
        ix = msortperm(xkdiff; rev = true)
        xk = [xk; (xk[ix[1:add]] + xk[ix[1:add].+1]) / 2]
        xk = sort(xk)
    end
    return xk
end

# ---------------------------------------------------------------------------
# Functions for displaying diagnostic information.

# Function called when opts.displayIter is set.
function _minimax_doDisplayIter(iter, err, h, delta, normf, diffx, m, n)
    @printf("%3g      %5.4e      %5.4e      %5.4e      %5.4e    %4g  %4g\n",
            iter, err, abs(h), delta / normf, diffx, m, n)
end

# ---------------------------------------------------------------------------
# Functions used by the CDF-based initialization routine

# MATLAB [~, ~, k] = histcounts(x, edges) (bin indices; edges increasing):
# bin k holds edges(k) <= x < edges(k+1), the last bin also x == edges(end);
# values outside the edges (or NaN) get 0.
function _minimax_histbin(x::Real, edges::AbstractVector)
    nd = length(edges)
    (isnan(x) || x < edges[1] || x > edges[end]) && return 0
    x == edges[end] && return nd - 1
    return searchsortedlast(edges, x)
end

# Piecewise linear function interpolating the data (xd(i), yd(i)), evaluated
# at the ni nodes xi.
function _minimax_pwiselin(xd, yd, ni, xi)
    nd = length(xd)
    xd = vec(xd)
    yd = vec(yd)
    xi = vec(xi)

    if nd == 1
        return fill(yd[1], ni)
    end

    k = [_minimax_histbin(x, xd) for x in xi]

    k[k.==0] .= 1
    k[k.==nd] .= nd - 1

    t = (xi - xd[k]) ./ (xd[k.+1] - xd[k])
    yi = (1 .- t) .* yd[k] + t .* yd[k.+1]
    return yi
end

# Generate a set of n reference points which follow a distribution of the xk
# nodes.  symType tells us if we are dealing with an even or odd function, in
# which case the new reference nodes are taken to be symmetric with respect to
# the middle of the approximation domain.
function _minimax_refGen(f, xk, n, symType)
    xx = linspace(-1, 1, length(xk))
    local nxk
    if symType == 0
        nxk = _minimax_pwiselin(xx, xk, n, linspace(-1, 1, n))

    # handling of even symmetries
    elseif symType == 1
        halfSize = Int(length(xx) / 2)
        halfn = floor(Int, n / 2)

        if xk[1] == f.domain[1]
            nxk = _minimax_pwiselin(xx[halfSize+1:end], xk[halfSize+1:end], halfn,
                                    linspace(xx[halfSize+1], xx[end], halfn))
            nxk = [nxk; -nxk[2:end]; f.domain[1]]
            nxk = sort(nxk)
        elseif xk[end] == f.domain[end]
            nxk = _minimax_pwiselin(xx[1:halfSize], xk[1:halfSize], halfn,
                                    linspace(xx[1], xx[halfSize], halfn))
            nxk = [nxk; -nxk[1:end-1]; f.domain[end]]
            nxk = sort(nxk)
        else
            nxk = _minimax_pwiselin(xx, xk, n, linspace(-1, 1, n))
        end

    # handling of odd symmetries
    else
        halfSize = Int((length(xx) - 1) / 2)
        halfn = floor(Int, (n - 1) / 2)

        if xk[1] == f.domain[1]
            nxk = _minimax_pwiselin(xx[halfSize+2:end], xk[halfSize+2:end], halfn,
                                    linspace(xx[halfSize+2], xx[end], halfn))
            nxk = [nxk; -nxk; f.domain[1]]
            nxk = sort(nxk)
        elseif xk[end] == f.domain[end]
            nxk = _minimax_pwiselin(xx[1:halfSize+1], xk[1:halfSize+1], halfn,
                                    linspace(xx[1], xx[halfSize+1], halfn))
            nxk = [nxk; -nxk; f.domain[end]]
            nxk = sort(nxk)
        else
            nxk = _minimax_pwiselin(xx, xk, n, linspace(-1, 1, n))
        end
    end
    return nxk
end

# ---------------------------------------------------------------------------
# AAAMN_LAWSON: near-best rational approximation of F (AAA followed by a
# Lawson process, i.e., an iterative reweighting), designed for computing
# good reference points for the rational minimax code.
#
#   r, pol, res, zer, z, Z, f, w, wf, errvec, p, q =
#       _minimax_aaamn_lawson(F, Z, m, n, options...; nargout)
#
# F: data values or a function; Z: sample points (optional); m, n: type
# (default (10, 10)); options "tol" (Lawson tolerance, 1e-5), "iter"
# (maximum Lawson iterations), "dom", "plot" (plotting is not available in
# the Julia port).  r = N/D with N(x) = sum_i wf(i)/(x-z(i)) and
# D(x) = sum_i w(i)/(x-z(i)); p, q chebfuns with r = p/q (nargout > 10;
# can be numerically unstable).
function _minimax_aaamn_lawson(F, varargin...; nargout::Int = 1)
    # parse inputs
    F, Z, m, n, Lawsoniter, tolLawson, doplot, tol, iterGiven =
        _minimax_parseInputslawson(F, varargin...)

    M = length(Z)                    # number of sample points
    mmax = m + 1
    nmax = n + 1                     # for coding convenience
    if !iterGiven                    # number of Lawson updates
        Lawsoniter = max(5, min(20, mmax, nmax))
    end
    Z = vec(Z)
    F = vec(F)                       # work with column vectors
    J = collect(1:M)                 # indices that are not support pts
    z = Float64[]
    f = Float64[]
    C = zeros(M, 0)                  # initializations
    errvec = Float64[]
    R = fill(mean(F), M)
    local w, wf, Q, mn, A, N, D
    for mn_ in 1:max(mmax, nmax)
        mn = mn_
        _, j = mfindmax(abs.(F - R))             # select next support point
        push!(z, Z[j])                           # update set of support points
        push!(f, F[j])                           # update set of data values
        deleteat!(J, findall(==(j), J))          # update index vector
        C = hcat(C, 1 ./ (Z .- Z[j]))            # next column of Cauchy matrix
        A = F .* C .- C .* transpose(f)          # Loewner matrix SF*C - C*Sf

        if mn > min(nmax, mmax)   # nondiagonal case, find projection subspace
            if mmax < nmax
                qv = copy(f)
            else
                qv = ones(length(z))
            end
            Q = _minimax_orthspace(z, mn - min(mmax, nmax), qv)   # projection subspace
            _, _, V = msvd0(A[J, :] * Q)                          # SVD on projected subspace
            w = Q * V[:, end]
        else
            _, _, V = msvd0(A[J, :])                              # SVD, no projection needed
            w = V[:, mn]                                          # weight vector
        end
        wf = w .* f
        N = C * (w .* f)
        D = C * w                                # numerator and denominator
        R = copy(F)
        R[J] = N[J] ./ D[J]                      # rational approximation
        err = norm(F - R, Inf)
        push!(errvec, err)                       # max error at sample points
        if err < tol * norm(F, Inf)
            break                                # stop if converged
        end
    end
    r = let z = copy(z), w = copy(w), f = copy(f)
        zz -> _minimax_rrint(zz, z, w, f)        # AAA approximant as function handle
    end

    # now start Lawson, in this mode we leave interpolation and work with
    # 'alpha-beta' mode.
    wei = ones(length(J))
    nrmbest = Inf
    if mn > min(nmax, mmax)   # Deal with projection for m neq n
        if mn > nmax
            A = [(F .* C) * Q -C]
        else   # need to redefine Q as not the same as AAA above
            qv = ones(length(z))
            Q = _minimax_orthspace(z, mn - min(mmax, nmax), qv)   # projection subspace
            A = [F .* C -(C * Q)]
        end
    else
        A = [F .* C -C]   # diagonal case
    end

    rate = 1.0          # default Lawson rate, will shrink if not converging
    nrmincreased = 0    # initialization
    for it in 1:Lawsoniter
        weiold = wei
        wei = wei .* abs.(F[J] - R[J]) .^ rate   # update Lawson weights
        wei = wei / sum(wei)                     # normalize
        if norm(weiold - wei) / norm(wei) < tolLawson   # declare Lawson converged
            break
        end
        # diagonal weight matrix
        _, _, V = msvd0(sqrt.(wei) .* A[J, :])   # weighted least-squares via SVD

        if mn > min(nmax, mmax)   # deal with nondiagonal case
            if mn > nmax
                w = Q * V[1:nmax, end]
                wf = V[nmax+1:end, end]
            else
                w = V[1:nmax, end]
                wf = Q * V[nmax+1:end, end]
            end
        else
            w = V[1:mn, end]
            wf = V[mn+1:2*mn, end]
        end
        f = wf ./ w                   # for compatibility with interpolatory-aaa
        N = C * wf
        D = C * w                     # numerator and denominator
        R = copy(F)
        R[J] = N[J] ./ D[J]           # rational approximation
        err = norm(F - R, Inf)
        push!(errvec, err)            # max error at sample points
        if err < nrmbest              # adopt best so far
            nrmbest = norm(F - R, Inf)
            r = let z = copy(z), w = copy(w), wf = copy(wf), f = copy(f)
                zz -> _minimax_rrab(zz, z, w, wf, f)   # AAA approximant as function handle
            end
        else
            nrmincreased = nrmincreased + 1
        end
        if nrmincreased >= 3          # perhaps not converging,
            rate = max(rate / 2, 0.01)   # make Lawson update conservative
            if doplot != 0
                cheb_warn("", "Lawson rate made conservative to $(num2str(rate))")
            end
            nrmincreased = 0
        end
        # (doplot: plotting of the error functions is not available.)
    end

    # compute poles and roots
    B = eye(mn + 1)
    B[1, 1] = 0
    E = [0 transpose(wf); ones(mn) diagm(z)]
    zer = _meigvals(E, B)
    zer = zer[.!isinf.(zer)]   # zeros
    E = [0 transpose(w); ones(mn) diagm(z)]
    pol = _meigvals(E, B)
    pol = pol[.!isinf.(pol)]   # poles
    dz = 1e-5 .* exp.(2im * pi .* collect(1:4) ./ 4)
    res = (r(pol .+ transpose(dz)) * dz) / 4   # residues

    p = nothing
    q = nothing
    if nargout > 10   # form p and q via N/D, NOTE: not always stable
        zs, ws, wfs = copy(z), copy(w), copy(wf)
        Dq = x -> _minimax_seqsum([ws[ii] / (x - zs[ii]) for ii in eachindex(zs)])
        Np = x -> _minimax_seqsum([wfs[ii] / (x - zs[ii]) for ii in eachindex(zs)])
        dom = [minimum(real.(Z)), maximum(real.(Z))]   # set domain
        x = chebpts(mmax + nmax + 1, dom)
        nodex = [_minimax_seqprod(xi .- zs) for xi in x]   # setup node values
        qvals = nodex .* Dq.(x)   # values of p,q
        pvals = nodex .* Np.(x)
        p = chebfun(pvals, dom)
        q = chebfun(qvals, dom)   # form chebfuns
    end
    out = (r, pol, res, zer, z, Z, f, w, wf, errvec, p, q)
    nargout <= 1 && return r
    return out
end

# parse inputs for AAAMN_Lawson
function _minimax_parseInputslawson(F, varargin...)
    args = collect(Any, varargin)
    # Check if F is empty:
    if F === nothing || (F isa AbstractArray && isempty(F))
        cheb_error("CHEBFUN:aaamn_lawson:emptyF", "No function given.")
    elseif F isa ChebFun
        if numColumns(F) != 1
            cheb_error("CHEBFUN:aaamn_lawson:nColF", "Input chebfun must have one column.")
        end
    end

    # Domain:
    dom = F isa ChebFun ? F.domain[[1, end]] : [-1.0, 1.0]

    # Sample points:
    Z = nothing
    if !isempty(args) && _approx_isfloat(args[1])
        if length(args[1]) > 2   # sample points Z given.
            Z = args[1]
            popfirst!(args)
        end
    end

    # m,n
    local m, n
    if !isempty(args) && _approx_isfloat(args[1])
        if length(args[1]) > 1   # input (f,Z,[m n])
            mn = args[1]
            m = mn[1]
            n = mn[2]
            popfirst!(args)
        elseif length(args) >= 2 && _approx_isfloat(args[2])   # input (f,Z,m,n)
            m = args[1]
            n = args[2]
            popfirst!(args)
            popfirst!(args)
        else
            m = args[1]
            n = m   # input (f,Z,m), default to diagonal type (m,m)
            popfirst!(args)
        end
    end

    if !(@isdefined m)
        cheb_warn("", "CHEBFUN:aaamn_lawson: type (m,n) not specified, default to (10,10)")
        m = 10
        n = 10
    end
    m = Int(m)
    n = Int(n)

    # Set defaults for other parameters:
    tolLawson = 1e-5                          # Relative tolerance for Lawson update.
    tol = 1e-15                               # AAA tolerance
    Lawsoniter = max(5, min(20, m, n))        # Maximum number of terms.
    doplot = 0                                # Don't plot intermediate functions unless specified
    iterGiven = false

    # Check if parameters have been provided:
    while !isempty(args)
        key = args[1]
        val = length(args) >= 2 ? args[2] : nothing
        if mstrncmpi(key, "tol", 3) || mstrncmpi(key, "tolLawson", 3)
            if val isa Real
                tolLawson = val       # Lawson tolerance
            end
        elseif mstrncmpi(key, "iter", 4) || mstrncmpi(key, "maxit", 5)
            if val isa Real
                Lawsoniter = Int(val)   # maximum Lawson iterations
                iterGiven = true
            else
                cheb_warn("", "CHEBFUN:aaamn_lawson:iter unspecified, use default itermax $(Lawsoniter)")
            end
        elseif mstrncmpi(key, "dom", 3)
            if val isa AbstractVector{<:Real} && length(val) == 2
                dom = Float64.(collect(val))
            end
            if F isa ChebFun && dom != F.domain[[1, end]]
                cheb_warn("CHEBFUN:aaamn_lawson:dom",
                          "Given domain does not match the domain of the chebfun.\nResults may be inaccurate.")
            end
        elseif mstrncmpi(key, "plot", 4)   # plot error functions
            if val isa Real
                doplot = val
            elseif mstrncmpi(val, "true", 4) || mstrncmpi(val, "on", 2)
                doplot = 1
            end
        else
            cheb_error("CHEBFUN:aaamn_lawson:UnknownArg", "Argument unknown.")
        end
        popfirst!(args)
        isempty(args) || popfirst!(args)
    end

    # Deal with Z and F:
    if Z === nothing && _approx_isfloat(F)
        # F is given as data values, pick same number of sample points:
        Z = linspace(dom[1], dom[2], length(F))
    end

    if Z !== nothing
        # Work with column vector:
        Z = _approx_float(vec(Z))
        M = length(Z)
        # Function values:
        if F isa ChebFun || F isa Function
            F = _approx_float(vec(_approx_evalF(F, Z)))
        elseif _approx_isfloat(F)
            F = _approx_float(vec(F))
            if length(F) != M
                cheb_error("CHEBFUN:aaamn_lawson:lengthFZ", "Inputs F and Z must have the same length.")
            end
        else
            cheb_error("CHEBFUN:aaamn_lawson:UnknownF", "Input for F not recognized.")
        end
    else
        # Z was not given: take as many points as reasonably possible.
        Z = linspace(dom[1], dom[end], 4000)
        if !_approx_isfloat(F)
            F = _approx_float(vec(_approx_evalF(F, Z)))
        end
    end
    return F, Z, m, n, Lawsoniter, tolLawson, doplot, tol, iterGiven
end

# generate function handle, interpolatory mode
function _minimax_rrint(zz, z, w, f)   # evaluate r at zz
    scalar = zz isa Number
    zv = scalar ? [zz] : vec(zz)
    CC = 1 ./ (zv .- transpose(z))   # Cauchy matrix
    r = (CC * (w .* f)) ./ (CC * w)  # AAA approx as vector
    ii = findall(isnan, r)           # Find values NaN = 0/0 if any
    for j in eachindex(ii)
        k = findfirst(==(zv[ii[j]]), z)
        k === nothing || (r[ii[j]] = f[k])   # Force interpolation there
    end
    scalar && return r[1]
    return reshape(r, size(zz))
end

# generate function handle, non-interpolatory mode
function _minimax_rrab(zz, z, w, wf, f)   # evaluate r at zz
    scalar = zz isa Number
    zv = scalar ? [zz] : vec(zz)
    CC = 1 ./ (zv .- transpose(z))   # Cauchy matrix
    r = (CC * wf) ./ (CC * w)        # AAA approx as vector
    ii = findall(isnan, r)           # Find values NaN = 0/0 if any
    for j in eachindex(ii)
        k = findfirst(==(zv[ii[j]]), z)
        k === nothing || (r[ii[j]] = f[k])   # Force interpolation there
    end
    scalar && return r[1]
    return reshape(r, size(zz))
end

# find null space for nondiagonal case m~=n: orthonormal projection space for (m,n)
function _minimax_orthspace(z, dim, q = ones(length(z)))
    Q = reshape(q / norm(q), :, 1)
    for ii in 2:dim   # orthogonal complement via Lanczos-type process
        Qtmp = z .* Q[:, end]
        Qtmp = Qtmp - Q * (Q' * Qtmp)   # orthogonalize
        Qtmp = Qtmp - Q * (Q' * Qtmp)   # orthogonalize again (CGS2)
        Qtmp = Qtmp / norm(Qtmp)        # normalize
        Q = [Q Qtmp]
    end
    L = length(z)
    F = qr(Q)
    Qf = F.Q * Matrix{eltype(F.factors)}(I, L, L)   # [Q,~] = qr(Q) (full)
    return conj.(Qf[:, dim+1:end])                  # desired null space
end

# Returns the roots of diff(vals) via a ChebyshevU colleague matrix; vals are
# values at Chebyshev points (or a function).
function _minimax_rootsdiff(vals, dom, err_handle = nothing)
    local n
    if length(vals) <= 1
        n = 2^5
        xx = chebpts(n + 1, dom)
        vals = vals(xx)
    else
        n = size(vals, 1) - 1
    end

    tol = 1e-3   # no need for high tolerance
    c = [1.0]    # initialize
    cU = Float64[]
    len = 0
    while (abs(c[end] / c[1]) > tol) && (n <= 2^6)   # sample until happy
        cc = mfft([vals[end:-1:1]; vals[2:end-1]]) / n
        cc[1] = cc[1] / 2
        c = real.(cc[1:n+1])                 # coeffs of f=err_handle in T
        cU = c[2:end] .* collect(1:length(c)-1)   # coeffs of df in U
        # simplify; no need to get full accuracy.  Then reorder to highest
        # coeffs first.
        lst = findlast(abs.(cU) / norm(cU) .> 1e-14)
        len = lst === nothing ? 0 : lst
        cU = reverse(cU[1:len])
        # constant function
        if length(cU) <= 1
            return Float64[]
        end
        if abs(c[end] / c[1]) > tol   # resample at finer grid
            n = 2 * n
            vals = err_handle((dom[1] + dom[end]) / 2 .+
                              cos.(pi .* collect(n:-1:0) ./ n) .* (dom[end] - dom[1]) ./ 2)
        end
    end

    if length(cU) <= 1
        return Float64[]   # constant function
    end

    local ei
    if length(cU) == 2
        # degree 1 polynomial: just take the root
        e1 = -cU[2] / (2 * cU[1])
        # remove root if outside domain
        ei = abs(e1) <= 1 + 1e-7 ? [e1] : Float64[]
    else
        # now construct colleague matrix for ChebyshevU
        oh = ones(len - 2) / 2
        C = diagm(1 => oh, -1 => oh)
        cU = -cU[2:end] / cU[1] / 2
        cU[2] = cU[2] + 0.5
        C[1, :] = cU
        ei = eigvals(C)
        # remove irrelevant roots
        ei = real.(ei[(abs.(imag.(ei)) .< 1e-5) .& (abs.(ei) .<= 1 + 1e-7)])
    end
    return (dom[1] + dom[2]) / 2 .+ ei .* (dom[2] - dom[1]) ./ 2   # map back to the subinterval
end

# Compute the poles and zeros of the barycentric approximant with weights
# alpha and beta.
function _minimax_pzeros(zj, alpha, beta, rh, m, n, dom)
    local pol, zer
    if n == 0 || beta === nothing || isempty(beta)
        pol = Float64[]
    else
        l = length(beta)

        # Compute poles via generalized eigenvalue problem:
        B = eye(l + 1)
        B[1, 1] = 0
        E = [0 transpose(beta); ones(l) diagm(zj)]
        pol = _meigvals(E, B)
        # Remove zeros of denominator at infinity:
        pol = pol[.!isinf.(pol)]

        rad = 1e-5   # radius for approximating residual

        if l - 1 > n   # superdiagonal case, remove irrelevant poles
            dz = rad .* exp.(2im * pi .* collect(1:4) ./ 4)
            res = (rh(pol .+ transpose(dz)) * dz) / 4   # residues
            ix = findall(abs.(res) .> 1e-10)            # pole with suff. residues
            pol = pol[ix]
            zerBern = abs.(pol .- dom[1]) + abs.(pol .- dom[2])   # Bernstein ellipse radius
            ix = msortperm(zerBern)                     # sort wrt radius
            pol = pol[ix[1:min(n, end)]]                # choose <=n zeros with largest residues
        end
    end

    if m == 0 && (alpha === nothing || isempty(alpha))
        zer = Float64[]
    else
        l = length(alpha)

        # Compute zeros via generalized eigenvalue problem:
        B = eye(l + 1)
        B[1, 1] = 0
        E = [0 transpose(alpha); ones(l) diagm(zj)]

        zer = _meigvals(E, B)
        # Remove zeros of numerator at infinity:
        zer = zer[.!isinf.(zer)]

        # subdiagonal case, remove irrelevant zeros:
        if l - 1 > m
            rad = 1e-5   # radius for approximating derivative
            dz = rad .* exp.(2im * pi .* collect(1:4) ./ 4)
            deriv = vec(sum(abs.((rh(zer) .- transpose(rh(dz))) ./ (zer .- transpose(dz))); dims = 2))
            deriv = deriv / 4
            ix = findall(abs.(deriv) .> 1e-10)

            zer = zer[ix]
            zerBern = abs.(zer .- dom[1]) + abs.(zer .- dom[2])
            ix = msortperm(zerBern)
            zer = zer[ix[1:min(m, end)]]
        end
    end
    return zer, pol
end
