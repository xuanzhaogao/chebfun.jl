# Port of trigratinterp.m: robust trigonometric rational interpolation or
# least-squares approximation (M. Javed).

"""
    r = trigratinterp(f, m, n, NN=[], xi=[], tol=1e-14)
    p, q, r, mu, nu, poles, residues = trigratinterp(f, m, n, ...; nargout=7)

Port of trigratinterp.m: the (m, n) trigonometric rational interpolant of `f`
on 2(m+n)+1 equidistant points (or a least-squares approximant on `NN`
points).  `f` can be a chebfun (its domain is used), a function (evaluated
pointwise) or a vector of 2(m+n)+1 data values (domain [-1, 1], or pass
`"dom", [a, b]`).  `p` and `q` are periodic chebfuns with `p(x)./q(x) ≈ f(x)`
and `r` evaluates the rational function.  `xi` may be a vector of nodes or
`"equi"`; `tol` (default 1e-14; 0 disables robustness) is the relative
tolerance for discarding components; `mu`, `nu` are the resulting degrees.
`poles` (and `residues`) are computed only for `nargout > 5` (`> 6`).  With
`nargout <= 1` only `r` is returned, as in MATLAB.

Reference: M. Javed, "Algorithms for trigonometric polynomial and rational
approximation", DPhil thesis, Oxford.
"""
function trigratinterp(fk, m, n, varargin...; nargout::Int = 1)
    # Parse the inputs.
    dom, fk, m, n, _, th, th_type, robustness_flag, interpolation_flag, tol =
        _trigratinterp_parseInputs(fk, m, n, varargin...)

    # Set up some values which we will use often.
    ts = tol * norm(fk, Inf)

    # Check for symmetries.
    fEven, fOdd = _trigratinterp_checkSymmetries(fk, th, th_type, ts)

    # Form matrices for the linear system for the coefficients.
    ac, bc, _ = _trigratinterp_trig_rat_interp(fk, m, n, th, fEven, fOdd,
                                                robustness_flag, interpolation_flag, ts)

    # Get the exact numerator and denominator degrees.
    mu = div(length(ac) - 1, 2)
    nu = div(length(bc) - 1, 2)

    # Build the numerator and denominator polynomials and create the output
    # function handle for evaluating the rational approximation.
    p, q, r = _trigratinterp_constructTrigRatApprox(ac, bc, dom, ts)

    # Normalize q to 1 if a type (m, 0) approximation is computed
    if n == 0 || nu == 0
        p = p ./ q
        q = q ./ q
    end

    # Compute poles and residues if requested.
    poles = Float64[]
    residues = Float64[]
    if nargout > 5
        if nargout > 6  # Compute residues.
            # Compute partial fraction expansion of r.
            residues, poles = residue(p, q)
            ind = msortperm(poles)
            poles = poles[ind]
            residues = residues[ind]
            # Residues are the coefficients of 1/(x - poles(j)):
            for j in 1:(length(poles)-1)
                if poles[j+1] == poles[j]
                    residues[j+1] = residues[j]
                end
            end
        else            # Just compute the poles.
            poles = roots(q, "all")
        end
    end

    nargout <= 1 && return r
    nargout <= 7 || cheb_error("CHEBFUN:CHEBFUN:ratinterp:nargout",
                               "Incorrect number of output arguments.")
    return (p, q, r, mu, nu, poles, residues)[1:nargout]
end

# --------------------------------------------------------------- Input parsing
function _trigratinterp_parseInputs(f, m, n, varargin...)
    args = collect(Any, varargin)

    if m < 0 || n < 0 || m != mround(m) || n != mround(n)
        cheb_error("CHEBFUN:trigratinterp:integers", "M and N must be non-negative integers.")
    end
    m = Int(m)
    n = Int(n)

    ## Deal with various inputs

    # Default domains:
    if _approx_isfloat(f) || (f isa Function && !(f isa ChebFun))
        dom = [-1.0, 1.0]
    elseif f isa ChebFun
        dom = f.domain[[1, end]]
    else
        cheb_error("CHEBFUN:trigratinterp:parseInput", "Can not recognize the input function F.")
    end

    # Check if domain is passed:
    if !isempty(args)
        domStrIndex = findfirst(a -> (a isa AbstractString || a isa Symbol) && lowercase(String(a)) == "dom", args)
        if domStrIndex !== nothing
            dom = Float64.(collect(args[domStrIndex+1]))
            if f isa ChebFun && any(dom .!= f.domain[[1, end]])
                cheb_error("CHEBFUN:trigratinterp:npoints", "F has different domain from the one passed")
            end
            deleteat!(args, [domStrIndex, domStrIndex + 1])
        end
    end

    # Now process the rest of the varargin; varargin can only have NN, xi, tol now.

    # First deal with NN
    if !isempty(args)
        NN = args[1]
        if NN isa Real && !(NN isa Bool)
            if rem(NN, 2) == 0
                cheb_warn("CHEBFUN:trigratinterp:npoints", "Number of points should be odd.")
            end
            if NN < 2 * (m + n) + 1
                cheb_error("CHEBFUN:trigratinterp:npoints", "NN must be >= 2*(M+N)+1.")
            end
            NN = Int(NN)
        elseif _isemptyval(NN)
            NN = 2 * (m + n) + 1
        else
            cheb_error("CHEBFUN:trigratinterp:npoints", "Can not recognize NN.")
        end
        popfirst!(args)
    else
        # Number of points not provided, use default:
        NN = 2 * (m + n) + 1
    end

    # Now deal with xi or xi_type
    # Check if a string specifying the types of points is passed:
    if !isempty(args)
        xi = args[1]
        if mstrncmpi(xi, "equi", 4) || _isemptyval(xi)
            xi_type = "equi"
            xi = trigpts(NN, dom)
        elseif _approx_isfloat(xi) && (xi isa AbstractVector || minimum(size(xi)) == 1)
            # Overwrite the length of points NN:
            NN = length(xi)
            # points are arbitrary:
            xi_type = "arbi"
            xi = _approx_float(vec(xi))
        else
            cheb_error("CHEBFUN:trigratinterp:xi", "Can not parse points XI.")
        end
        popfirst!(args)
    else
        xi_type = "equi"
        xi = trigpts(NN, dom)
    end

    if !isempty(args)
        # tol should be 0 for no robustness:
        tol = args[1]
        if !(tol isa Real) || tol < 0
            cheb_error("CHEBFUN:trigratinterp:tol", "tol must be a positive number.")
        end
    else
        # default robustness tolerance:
        tol = 1e-14
    end

    # Make sure domain is valid:
    if length(dom) != 2
        cheb_error("CHEBFUN:trigratinterp:badDom1", "Domain should be a 1 x 2 row vector of endpoints.")
    end
    if dom[2] - dom[1] <= 0
        cheb_error("CHEBFUN:trigratinterp:badDom2", "Invalid domain.")
    end

    # Sort the nodes and make sure they are within the domain:
    xi = msort(xi)
    if (minimum(xi) < dom[1]) || (maximum(xi) > dom[2])
        cheb_error("CHEBFUN:trigratinterp:domXI", "Input vector XI must be within the domain.")
    end

    if rem(length(xi), 2) == 0
        cheb_warn("CHEBFUN:trigratinterp:evenNumberOfPoints", "Input vector XI does not have odd number of points.")
    end

    if !isreal(xi)
        cheb_error("CHEBFUN:trigratinterp:realXI", "Input vector XI must be real.")
    end

    if _approx_isfloat(f)
        fk = _approx_float(vec(f isa Number ? [f] : f))
    else
        # If we were given a function handle or CHEBFUN, sample it on the grid.
        fk = _approx_float(vec(_approx_evalF(f, xi)))
    end

    if length(fk) != NN
        cheb_error("CHEBFUN:trigratinterp:lengthF", "Input vector F does not have the correct length.")
    end

    # Scale nodes to [-1 1].
    xi = 2.0 .* (xi .- 0.5 * sum(dom)) ./ (dom[2] - dom[1])
    if (minimum(xi) == -1) && (maximum(xi) == 1)
        cheb_error("CHEBFUN:trigratinterp:duplicate",
                   "Periodic interval cannot have both -1 and 1 as points of interpolation.")
    end

    # Check if robustness is disabled:
    robustness_flag = tol != 0

    # Check if we are interpolating or doing least-squares:
    interpolation_flag = NN == 2 * (m + n) + 1

    return dom, fk, m, n, NN, xi, xi_type, robustness_flag, interpolation_flag, float(tol)
end

# -----------------------------------------------------------------------------
# Check symmetries for trigonometric functions.
function _trigratinterp_checkSymmetries(f, xi, xi_type, tol)
    fEven = false
    fOdd = false
    N = length(xi)
    if mstrncmpi(xi_type, "equi", 4)
        # The point at the left end i.e. f(-1) is left out while checking for
        # symmetry.
        if mod(N, 2) == 1
            M = floor(Int, N / 2)
            fl = f[2:M+1]
            fr = f[end:-1:M+2]
        else
            M = div(N, 2)
            fl = f[2:M+1]
            fr = f[end:-1:M+1]
        end
        fEven = norm(fl - fr, Inf) < tol
        fOdd = norm(fl + fr, Inf) < tol
    else
        # Other nodes.
        idx = msortperm(xi)
        xi = xi[idx]
        f = f[idx]
        if xi[1] == -1
            if mod(N, 2) == 1
                M = floor(Int, N / 2)
                xl = xi[2:M+1]
                xr = xi[end:-1:M+2]
                fl = f[2:M+1]
                fr = f[end:-1:M+2]
            else
                M = div(N, 2)
                xl = xi[2:M+1]
                xr = xi[end:-1:M+1]
                fl = f[2:M+1]
                fr = f[end:-1:M+1]
            end
        elseif xi[end] == 1
            if mod(N, 2) == 1
                M = floor(Int, N / 2)
                xl = xi[1:M]
                xr = xi[end-1:-1:M+1]
                fl = f[1:M]
                fr = f[end-1:-1:M+1]
            else
                M = div(N, 2)
                xl = xi[1:M]
                xr = xi[end-1:-1:M]
                fl = f[1:M]
                fr = f[end-1:-1:M]
            end
        else
            if mod(N, 2) == 1
                M = ceil(Int, N / 2)
                xl = xi[1:M]
                xr = xi[end:-1:M]
                fl = f[1:M]
                fr = f[end:-1:M]
            else
                M = div(N, 2)
                xl = xi[1:M]
                xr = xi[end:-1:M+1]
                fl = f[1:M]
                fr = f[end:-1:M+1]
            end
        end

        if norm(xl + xr, Inf) < tol
            # The nodes are symmetric, check values:
            fEven = norm(fl - fr, Inf) < tol
            fOdd = norm(fl + fr, Inf) < tol
        end
    end
    return fEven, fOdd
end

# Input: th has the points of interpolation, m, n are degrees of p and q and
# T is the period.  Output P: length(th) x 2m+1, Q: length(th) x 2n+1.
function _trigratinterp_construct_matrices(th, m, n, T)
    P = zeros(length(th), 2 * m + 1)
    Q = zeros(length(th), 2 * n + 1)
    # Construct P:
    P[:, 1] .= 1
    for j in 1:m
        P[:, 2j] = sin.(2 * j * pi / T .* th)
        P[:, 2j+1] = cos.(2 * j * pi / T .* th)
    end
    # Construct Q:
    Q[:, 1] .= 1
    for j in 1:n
        Q[:, 2j] = sin.(2 * j * pi / T .* th)
        Q[:, 2j+1] = cos.(2 * j * pi / T .* th)
    end
    return P, Q
end

# Coefficients of p and q (complex exponential basis) from the right singular
# vectors V of the matrix of the (linearized) interpolation problem.
function _trigratinterp_getCoeffs(V, m, n, fEven, fOdd)
    if fEven || fOdd
        if fEven
            a = V[1:m+1, end]
            b = V[m+2:end, end]
            tmp = zeros(eltype(V), 2 * m + 1)
            tmp[1:2:end] = a
            a = tmp
            tmp = zeros(eltype(V), 2 * n + 1)
            tmp[1:2:end] = b
            b = tmp
        else
            a = V[1:m, end]
            b = V[m+1:end, end]
            tmp = zeros(eltype(V), 2 * m + 1)
            tmp[2:2:end] = a
            a = tmp
            tmp = zeros(eltype(V), 2 * n + 1)
            tmp[1:2:end] = b
            b = tmp
        end
    else
        a = V[1:2*m+1, end]
        b = V[2*m+2:end, end]
    end
    ac = _trigratinterp_sincosine_to_exponential(a)
    bc = _trigratinterp_sincosine_to_exponential(b)
    return ac, bc
end

function _trigratinterp_trig_rat_interp(fk, m, n, th, fEven, fOdd, robustness_flag, interpolation_flag, tol)
    stdDomain = [-1.0, 1.0]
    fEven = false
    fOdd = false
    T = stdDomain[end] - stdDomain[1]
    local ac, bc, s
    while true
        # Set up the matrices:
        P, Q = _trigratinterp_construct_matrices(th, m, n, T)
        N = m + n
        if fEven && interpolation_flag
            th = th[1:N+1]
            fk = fk[1:N+1]
            P = P[1:N+1, 1:2:end]  # only cosines
            Q = Q[1:N+1, 1:2:end]  # only cosines
        elseif fOdd && interpolation_flag
            th = th[1:N]
            fk = fk[1:N]
            P = P[1:N, 2:2:end]    # only sines
            Q = Q[1:N, 1:2:end]    # only cosines
        end

        # Scale the matrix whose null space we want to find ([P, -D*Q] with
        # D = diag(fk)):
        sysMat = [P -(fk .* Q)]
        sysMat = (1 ./ max.(abs.(fk), 1)) .* sysMat

        # Apply SVD to find the null space:
        F = svd(sysMat; full = true)
        V = F.V

        # Get the coefficients of p and q in complex exponential basis:
        ac, bc = _trigratinterp_getCoeffs(V, m, n, fEven, fOdd)

        # Chop small coefficients at ends:
        ac = _trigratinterp_chopCoeffs(ac, tol)
        bc = _trigratinterp_chopCoeffs(bc, tol)

        # Singular values of the problem:
        s = F.S

        # Degree reduction based on small singular values.  The code exits
        # the loop if there are less than 2 small singular values.
        mold = m
        m = min(div(length(ac) - 1, 2), m)

        n_big = findlast(abs.(s) .> tol)
        n_big_sing_vals = n_big === nothing ? 0 : n_big
        n_small_sing_vals = length(s) - n_big_sing_vals
        local reduction
        if fEven || fOdd
            if (n_small_sing_vals < 2) || !robustness_flag
                break
            else
                reduction = n_small_sing_vals
            end
        elseif (n_small_sing_vals < 2) || !robustness_flag
            break
        else
            reduction = floor(Int, n_small_sing_vals / 2)
        end
        n_new = n - reduction
        if n_new >= 0
            n = n_new
        elseif m == mold
            # (MATLAB would repeat the same iteration forever here.)
            break
        end
    end
    return ac, bc, s
end

# ------------------------------------ Functions for assembling the rational interpolant.
function _trigratinterp_constructTrigRatApprox(ac, bc, dom, tol)
    # Construct chebfuns on the standard domain
    stdDomain = [-1.0, 1.0]
    p = chebfun(ac, "coeffs", "trig")
    q = chebfun(bc, "coeffs", "trig")

    # Map to new domain if needed
    if any(dom .!= stdDomain)
        p = newDomain(p, dom)
        q = newDomain(q, dom)
    end

    # Return the function handle:
    # [TODO]: this should use trigbary instead
    r = x -> feval(p, x) ./ feval(q, x)
    return p, q, r
end

# Input: double sided coeffs in vector a with wavenumbers -k to k where
# k = (length(a)-1)/2.  Output: b such that at least one of b_k and b_{-k}
# is greater than tol in abs value.
function _trigratinterp_chopCoeffs(a, tol)
    # Handle the empty case:
    isempty(a) && return a
    # The trivial case of a constant:
    n = length(a)
    n <= 1 && return a
    if mod(n, 2) == 0
        cheb_error("CHEBFUN:trigratinterp:chopCoeffs", "coefficients must be odd in length")
    end
    # Chop the tails:
    midIdx = div(n + 1, 2)
    a1 = abs.(a[midIdx:end])
    a2 = abs.(a[midIdx:-1:1])
    aa = (a1 + a2) / 2
    idx = findlast(abs.(aa) .> tol)
    idx === nothing && return a[1:0]
    return a[midIdx-idx+1:midIdx+idx-1]
end

# Input vector a has a_1 + a_2 sin + a_3 cos + a_4 sin + ...
# Output vector has ... + c_-1 exp() + c_0 + c_1 exp() + ...
function _trigratinterp_sincosine_to_exponential(a)
    tmp = (a[3:2:end] .- 1im .* a[2:2:end]) ./ 2
    return [reverse(conj.(tmp)); a[1]; tmp]
end
