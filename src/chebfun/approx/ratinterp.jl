# Port of ratinterp.m: robust rational interpolation or least-squares
# approximation (Gonnet, Pachon & Trefethen).

"""
    r = ratinterp(f, m, n, NN=[], xi=[], tol=1e-14)
    p, q, r, mu, nu, poles, residues = ratinterp(f, m, n, NN, xi, tol; nargout=7)
    ... = ratinterp(dom, f, m, n, ...)

Port of ratinterp.m: robust rational interpolation or least-squares
approximation.  `p, q, r = ratinterp(f, m, n; nargout=3)` computes the (m, n)
rational interpolant of `f` on the m+n+1 Chebyshev points of the second kind.
`f` can be a chebfun, a function (evaluated pointwise) or a vector of m+n+1
data values.  If `f` is a chebfun, its domain is used, otherwise [-1, 1] (or
`dom`, a 2-vector given as first argument).  `p` and `q` are chebfuns with
`p(x)./q(x) ≈ f(x)` and `r` is a function evaluating the rational
interpolant.

`NN` (or `nothing`) gives the number of nodes for a least-squares
approximation; `xi` gives the nodes (a vector) or one of the strings
`"type0"`/`"unitroots"`, `"type1"`, `"type2"`, `"equidistant"`.  `tol`
(default 1e-14, 0 disables robustness) is the relative tolerance below which
components are discarded; `mu`, `nu` are the resulting degrees.  `poles` (and
`residues`, via `residue(p, q)`) are computed only when `nargout > 5`
(`nargout > 6`).  With `nargout <= 1` only `r` is returned, as in MATLAB.

References: Gonnet, Pachon & Trefethen, ETNA 38 (2011); Pachon, Gonnet &
van Deun, SINUM (2011).
"""
function ratinterp(varargin...; nargout::Int = 1)
    # Parse the inputs.
    dom, f, m, n, NN, xi, xi_type, tol = _ratinterp_parseInputs(varargin...)

    # Set up some values which we will use often.
    N = NN - 1
    N1 = N + 1
    ts = tol * norm(f, Inf)

    # Check for symmetries.
    fEven, fOdd = _ratinterp_checkSymmetries(f, xi, xi_type, N, N1, ts)

    # Form matrices for the linear system for the coefficients.
    Z, R = _ratinterp_assembleMatrices(f, n, xi, xi_type, N1)

    # Compute coefficients of the numerator and denominator.
    b, n = _ratinterp_computeDenominatorCoeffs(Z, m, n, fEven, fOdd, N1, ts)

    a = _ratinterp_computeNumeratorCoeffs(f, m, n, xi_type, Z, b, fEven, fOdd, N, N1)
    a, b = _ratinterp_trimCoeffs(a, b, tol, ts)

    # Get the exact numerator and denominator degrees.
    mu = length(a) - 1
    nu = length(b) - 1

    # Build the numerator and denominator polynomials and create the output
    # function handle for evaluating the rational approximation.
    p, q, r = _ratinterp_constructRatApprox(xi_type, R, a, b, mu, nu, dom)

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
            # Residues are the coefficients of 1/(x - poles(j))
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
_ratinterp_isdom(d) = (d isa AbstractVector{<:Real} || d isa AbstractMatrix{<:Real}) && length(d) == 2

function _ratinterp_parseInputs(varargin...)
    args = collect(Any, varargin)
    nargin = length(args)
    # Make sure we have the correct number of arguments.
    if nargin < 3
        cheb_error("CHEBFUN:ratinterp:tooFewArgs", "Not enough input arguments.")
    elseif nargin > 7
        cheb_error("CHEBFUN:ratinterp:tooManyArgs", "Too many input arguments.")
    end

    # Deal with the domain input.  (A MATLAB 1 x 2 domain is recognised as a
    # length-2 real vector followed by the function or data, not a degree.)
    if nargin == 7
        dom = popfirst!(args)
        if !_isemptyval(dom) && !_ratinterp_isdom(dom)
            cheb_error("CHEBFUN:ratinterp:badDom1", "Domain should be a 1 x 2 row vector of endpoints.")
        end
        if !_isemptyval(dom) && dom[2] - dom[1] <= 0
            cheb_error("CHEBFUN:ratinterp:badDom2", "Invalid domain.")
        end
    elseif nargin >= 4 && (args[1] === nothing || (_ratinterp_isdom(args[1]) && !(args[2] isa Number)))
        dom = popfirst!(args)
    else
        dom = nothing
    end

    # Extract the rest of the input arguments.  After this, all arguments will
    # either be empty (nothing) or have their user-supplied values.
    while length(args) < 6
        push!(args, nothing)
    end
    f, m, n, NN, xi, tol = args

    # Mandatory arguments are mandatory.
    if _isemptyval(f) || _isemptyval(m) || _isemptyval(n)
        cheb_error("CHEBFUN:ratinterp:mandatoryArgs",
                   "Interpolation data and polynomial degrees must be specified.")
    end
    m = Int(m)
    n = Int(n)

    # Set the domain if the user did not specify it.
    if _isemptyval(dom)
        if f isa ChebFun
            dom = domain(f)
            dom = dom[[1, end]]
        else
            dom = [-1.0, 1.0]
        end
    end
    dom = Float64.(vec(collect(dom)))

    # Determine the number of interpolation nodes.
    if _isemptyval(NN)
        if !_isemptyval(xi) && _approx_isfloat(xi)
            NN = length(xi)
        elseif _approx_isfloat(f)
            NN = length(f)
        else
            NN = m + n + 1
        end
    else
        NN = Int(NN)
        if NN < m + n + 1
            cheb_error("CHEBFUN:ratinterp:nodeCount", "Number of nodes NN should be at least M + N + 1.")
        end
    end

    # Construct the interpolation nodes and get their type.
    if _isemptyval(xi)
        xi = chebpts(NN, 2)
        xi_type = "TYPE2"
    elseif _approx_isfloat(xi)                         # Arbitrary nodes.
        if length(xi) != NN
            cheb_error("CHEBFUN:ratinterp:lengthXI", "Input vector XI does not have the correct length.")
        end
        xi = 2.0 .* (_approx_float(vec(xi)) .- 0.5 * sum(dom)) ./ (dom[2] - dom[1])  # Scale nodes to [-1 1].
        xi_type = "ARBITRARY"
    elseif xi isa AbstractString || xi isa Symbol
        xi = String(xi)
        xi_type = xi
        if lowercase(xi) == "type0" || lowercase(xi) == "unitroots"   # Roots of unity.
            xi_type = "TYPE0"
            xi = exp.(2im * pi .* collect(0:(NN-1)) ./ NN)
        elseif lowercase(xi) == "type1"                    # 1st Chebyshev.
            xi = chebpts(NN, 1)
        elseif lowercase(xi) == "type2"                    # 2nd Chebyshev.
            xi = chebpts(NN, 2)
        elseif mstrncmpi(xi, "EQUI", 4)                    # Equispaced.
            xi = linspace(-1, 1, NN)
        else
            cheb_error("CHEBFUN:ratinterp:badXIType", "Unrecognized type of nodes XI.")
        end
    else
        cheb_error("CHEBFUN:ratinterp:badXI", "XI must be a vector of nodes or a string.")
    end

    # If we were given a function handle or CHEBFUN, sample it on the grid.
    if !_approx_isfloat(f)
        f = _approx_float(vec(_approx_evalF(f, 0.5 * sum(dom) .+ 0.5 * (dom[2] - dom[1]) .* xi)))
    else
        f = _approx_float(vec(f isa Number ? [f] : f))
        if length(f) != NN
            cheb_error("CHEBFUN:ratinterp:lengthF", "Input vector F does not have the correct length.")
        end
    end
    f = narrowreal(f)

    # Set the default robustness tolerance.
    if _isemptyval(tol)
        tol = 1e-14
    end

    return dom, f, m, n, NN, xi, xi_type, float(tol)
end

# ---------------------- Functions for computing the numerator and denominator.
_ratinterp_istype(xi_type) = mstrncmpi(xi_type, "TYPE", 4)

function _ratinterp_checkSymmetries(f, xi, xi_type, N, N1, ts)
    fEven = false
    fOdd = false

    if _ratinterp_istype(xi_type)
        if xi_type[5] == '0'   # Roots of unity.
            if mod(N, 2) == 1
                M = floor(Int, N / 2)
                fl = f[2:(M+1)]
                fr = f[(N+2-M):end]
                fEven = norm(fl - fr, Inf) < ts
                fOdd = norm(fl + fr, Inf) < ts
            end
        else                   # 1st/2nd-kind Chebyshev points.
            M = ceil(Int, N / 2)
            fl = f[1:M]
            fr = f[end:-1:(N1-M+1)]
            fEven = norm(fl - fr, Inf) < ts
            fOdd = norm(fl + fr, Inf) < ts
        end
    else                       # Other nodes.
        M = floor(Int, N / 2)
        ind = msortperm(xi)
        xs = xi[ind]
        xl = xs[1:(M+1)]
        xr = xs[end:-1:(N1-M)]
        if norm(xl + xr, Inf) < ts
            xi = xs
            f = f[ind]
            M = ceil(Int, N / 2)
            fl = f[1:M]
            fr = f[end:-1:(N1-M+1)]
            fEven = norm(fl - fr, Inf) < ts
            fOdd = norm(fl + fr, Inf) < ts
        end
    end
    return fEven, fOdd
end

function _ratinterp_assembleMatrices(f, n, xi, xi_type, N1)
    if _ratinterp_istype(xi_type)
        if xi_type[5] == '0'          # Roots of unity.
            row = conj.(fft(complex.(conj.(f)))) ./ N1
            col = fft(complex.(f)) ./ N1
            col[1] = row[1]
            Z = toeplitz(col, row[1:(n+1)])
        elseif xi_type[5] == '1'      # 1st-kind Chebyshev points.
            D = coeffs2vals(ChebTech1, eye(N1))
            Z = vals2coeffs(ChebTech1, f .* D[:, 1:(n+1)])
        else                          # 2nd-kind Chebyshev points.
            D = coeffs2vals(ChebTech2, eye(N1))
            Z = vals2coeffs(ChebTech2, f .* D[:, 1:(n+1)])
        end
        R = nothing
    else                              # Other nodes.
        T = promote_type(eltype(xi), Float64)
        C = ones(T, N1, max(N1, 2))   # (MATLAB grows C to 2 columns if N1 = 1)
        C[:, 2] = xi
        for k in 3:N1
            C[:, k] = 2 .* xi .* C[:, k-1] .- C[:, k-2]
        end
        if N1 == 1
            C = C[:, 1:2]
        else
            C = C[:, 1:N1]
        end
        F = qr(C)
        R = Matrix(F.R)
        C = F.Q * Matrix{eltype(F.factors)}(I, N1, N1)
        Z = C' * (f .* C[:, 1:(n+1)])
    end
    return Z, R
end

function _ratinterp_computeDenominatorCoeffs(Z, m, n, fEven, fOdd, N1, ts)
    shift = xor(fEven, mod(m, 2) == 1) ? 1 : 0
    local b
    if (n > 0) && (!(fOdd || fEven) || (n > 1))
        while true
            # Compute the SVD of the lower part of Z.
            if !(fOdd || fEven)
                _, s, V = msvd0(Z[(m+2):N1, 1:(n+1)])
                ns = n
                b = V[:, end]
            else
                _, s, V = msvd0(Z[(m+2+shift):2:N1, 1:2:(n+1)])
                ns = floor(Int, n / 2)
                b = zeros(eltype(V), n + 1)
                b[1:2:end] = V[:, end]
            end

            # Get the smallest singular value.
            ssv = s[ns]

            if ssv > ts
                # Stop if converged.
                break
            else
                # Reduce denominator degree.
                sv = s[1:ns]
                if fEven || fOdd
                    n = n - 2 * sum(sv .- ssv .<= ts)
                else
                    n = n - sum(sv .- ssv .<= ts)
                end

                # Terminate if denominator is trivial.
                if n == 0
                    b = [1.0]
                    break
                elseif n == 1
                    if fEven
                        b = [1.0, 0.0]
                        break
                    elseif fOdd
                        b = [0.0, 1.0]
                        break
                    end
                end
            end
        end
    elseif n > 0
        if fEven
            b = [1.0, 0.0]
        elseif fOdd
            b = [0.0, 1.0]
        end
    else
        b = [1.0]
    end
    return b, n
end

function _ratinterp_computeNumeratorCoeffs(f, m, n, xi_type, Z, b, fEven, fOdd, N, N1)
    if _ratinterp_istype(xi_type)
        if xi_type[5] == '0'      # Roots of unity.
            a = fft(ifft([complex.(b); zeros(N1 - length(b))]) .* f)
            a = a[1:(m+1)]
        elseif xi_type[5] == '1'  # 1st-kind Chebyshev points.
            b_pad = [b; zeros(N - n)]
            a = vec(vals2coeffs(ChebTech1, coeffs2vals(ChebTech1, b_pad) .* f))
            a = a[1:(m+1)]
        else                      # 2nd-kind Chebyshev points.
            b_pad = [b; zeros(N - n)]
            a = vec(vals2coeffs(ChebTech2, coeffs2vals(ChebTech2, b_pad) .* f))
            a = a[1:(m+1)]
        end
    else
        a = Z[1:(m+1), 1:(n+1)] * b
    end
    a = copy(a)
    if fEven
        a[2:2:end] .= 0
    elseif fOdd
        a[1:2:end] .= 0
    end
    return a
end

function _ratinterp_trimCoeffs(a, b, tol, ts)
    at = a
    bt = b
    if tol > 0
        # Nonnegligible coefficients.
        nna = abs.(at) .> ts
        nnb = abs.(bt) .> tol
        # Discard trailing zeros.
        la = findlast(nna)
        lb = findlast(nnb)
        at = at[1:(la === nothing ? 0 : la)]
        bt = bt[1:(lb === nothing ? 0 : lb)]
        # Remove small leading coefficients.
        while !isempty(at) && !isempty(bt) && (abs(at[1]) < ts) && (abs(bt[1]) < ts)
            at = at[2:end]
            bt = bt[2:end]
        end
    end
    # Zero function special case.
    if isempty(at)
        at = [0.0]
        bt = [1.0]
    end
    return at, bt
end

# --------------------------------- Functions for assembling the rational interpolant.
function _ratinterp_constructRatApprox(xi_type, R, a, b, mu, nu, dom)
    if _ratinterp_istype(xi_type)
        if xi_type[5] == '0'      # Roots of unity.
            return _ratinterp_constructRatApproxROU(a, b, mu, nu, dom)
        elseif xi_type[5] == '1'  # 1st-kind Chebyshev points.
            return _ratinterp_constructRatApproxCheb1(a, b, mu, nu, dom)
        else                      # 2nd-kind Chebyshev points.
            return _ratinterp_constructRatApproxCheb2(a, b, mu, nu, dom)
        end
    else                          # Arbitrary points.
        return _ratinterp_constructRatApproxArb(R, a, b, mu, nu, dom)
    end
end

function _ratinterp_constructRatApproxROU(a, b, mu, nu, dom)
    md = 0.5 * sum(dom)
    ihd = 2.0 / (dom[2] - dom[1])

    # For speed, compute p(x) and q(x) using Horner's scheme and form CHEBFUNs.

    # Build the numerator polynomial.
    x = chebpts(mu + 1)
    px = a[end] .* ones(mu + 1)
    for k in mu:-1:1
        px = a[k] .+ x .* px
    end
    p = chebfun(px, dom, "tech", ChebTech2)

    # Build the denominator polynomial and form the function handle.
    if nu > 0
        x = chebpts(nu + 1)
        qx = b[end] .* ones(nu + 1)
        for k in nu:-1:1
            qx = b[k] .+ x .* qx
        end
        q = chebfun(qx, dom, "tech", ChebTech2)
        ar = a[(mu+1):-1:1]
        br = b[(nu+1):-1:1]
        r = x -> polyval(ar, ihd .* (x .- md)) ./ polyval(br, ihd .* (x .- md))
    else
        q = chebfun(b, dom, "tech", ChebTech2)
        ar = a[(mu+1):-1:1]
        b1 = b[1]
        r = x -> polyval(ar, ihd .* (x .- md)) ./ b1
    end
    return p, q, r
end

function _ratinterp_constructRatApproxCheb1(a, b, mu, nu, dom)
    md = 0.5 * sum(dom)
    ihd = 2.0 / (dom[2] - dom[1])

    # Build the numerator polynomial.
    px = vec(coeffs2vals(ChebTech1, a))
    p = chebfun(px, dom, "tech", ChebTech1)

    # Build the denominator polynomial and form the function handle.
    if nu > 0
        qx = vec(coeffs2vals(ChebTech1, b))

        wp = sin.((2 .* collect(0:mu) .+ 1) .* pi ./ (2 * (mu + 1)))
        wp[2:2:end] = -wp[2:2:end]
        wp = wp .* 2.0^(mu - nu) ./ (mu + 1) .* (nu + 1)

        wq = sin.((2 .* collect(0:nu) .+ 1) .* pi ./ (2 * (nu + 1)))
        wq[2:2:end] = -wq[2:2:end]

        q = chebfun(qx, dom, "tech", ChebTech1)

        xp = chebpts(mu + 1, 1)
        xq = chebpts(nu + 1, 1)
        r = x -> _ratinterp_ratbary(ihd .* (x .- md), px, qx, xp, xq, wp, wq)
    else
        q = chebfun(b, dom, "tech", ChebTech1)
        b1 = b[1]
        r = x -> p(x) ./ b1
    end
    return p, q, r
end

function _ratinterp_constructRatApproxCheb2(a, b, mu, nu, dom)
    md = 0.5 * sum(dom)
    ihd = 2.0 / (dom[2] - dom[1])

    # Build the numerator polynomial.
    p = chebfun(a, dom, "coeffs")

    # Build the denominator polynomial and form the function handle.
    if nu > 0
        q = chebfun(b, dom, "coeffs")

        px = vec(coeffs2vals(ChebTech2, a))
        qx = vec(coeffs2vals(ChebTech2, b))

        wp = ones(mu + 1)
        wp[2:2:end] .= -1
        wp[1] = 0.5
        wp[end] = 0.5 * wp[end]
        wp = wp .* (-2.0)^(mu - nu) ./ mu .* nu

        wq = ones(nu + 1)
        wq[2:2:end] .= -1
        wq[1] = 0.5
        wq[end] = 0.5 * wq[end]

        xp = chebpts(mu + 1, 2)
        xq = chebpts(nu + 1, 2)
        r = x -> _ratinterp_ratbary(ihd .* (x .- md), px, qx, xp, xq, wp, wq)
    else
        q = chebfun(b, dom, "tech", ChebTech2)
        b1 = b[1]
        r = x -> p(x) ./ b1
    end
    return p, q, r
end

function _ratinterp_constructRatApproxArb(R, a, b, mu, nu, dom)
    # Compute basis C at the mu + 1 and nu + 1 Chebyshev points and form a CHEBFUN.

    # Build the numerator polynomial.
    Cf = _ratinterp_chebbasis(mu)
    Cf = _ratinterp_mrdivide(Cf, R[1:(mu+1), 1:(mu+1)])
    p = chebfun(Cf[:, 1:(mu+1)] * a, dom, "tech", ChebTech2)

    # Build the denominator polynomial and form the function handle.
    if nu > 0
        Cf = _ratinterp_chebbasis(nu)
        Cf = _ratinterp_mrdivide(Cf, R[1:(nu+1), 1:(nu+1)])
        q = chebfun(Cf[:, 1:nu+1] * b, dom, "tech", ChebTech2)
        r = x -> p(x) ./ q(x)
    else
        c = b ./ R[1, 1]
        q = chebfun(c, dom, "tech", ChebTech2)
        c1 = c[1]
        r = x -> p(x) ./ c1
    end
    return p, q, r
end

# MATLAB A / B (a 1 x 1 B acts as a scalar).
_ratinterp_mrdivide(A, B) = size(B) == (1, 1) ? A ./ B[1, 1] : A / B

# MATLAB: Cf = ones(k+1); Cf(:,2) = chebpts(k+1); three-term recurrence.  (For
# k = 0, MATLAB grows Cf to 1 x 2.)
function _ratinterp_chebbasis(k)
    x = chebpts(k + 1)
    Cf = ones(k + 1, max(k + 1, 2))
    Cf[:, 2] = x
    for j in 3:(k+1)
        Cf[:, j] = 2 .* Cf[:, 2] .* Cf[:, j-1] .- Cf[:, j-2]
    end
    return k == 0 ? Cf[:, 1:2] : Cf[:, 1:k+1]
end

# ----------------------------------------------------- Rational barycentric formula.
"""
Evaluate the rational function P/Q at the points in the array `x`, where P
and Q are given in Lagrange form by their values `px`, `qx` at the nodes `xp`,
`xq` with barycentric weights `wp`, `wq` (first-kind barycentric formula for
P and Q individually, then the quotient).  (Port of the private RATBARY of
ratinterp.m.)
"""
function _ratinterp_ratbary(x, px, qx, xp, xq, wp, wq)
    scalarx = x isa Number
    xa = scalarx ? [x] : x
    T = promote_type(eltype(xa), eltype(px), eltype(qx), Float64)
    y = zeros(T, size(xa))

    # Handle matrices of evaluation points one column at a time.
    if xa isa AbstractMatrix && size(xa, 1) > 1 && size(xa, 2) > 1
        for k in axes(xa, 2)
            y[:, k] = _ratinterp_ratbary(xa[:, k], px, qx, xp, xq, wp, wq)
        end
        return y
    end

    # Degrees of the polynomials involved (plus 1).
    np = length(px)
    nq = length(qx)

    # Multiply by the barycentric weights.
    pxw = transpose(px) .* transpose(wp)
    qxw = transpose(qx) .* transpose(wq)

    xv = vec(xa)
    for i in eachindex(xv)
        # Compute the sum in the first-kind barycentric formula for p.
        dxpinv = 1.0 ./ (xv[i] .- vec(xp))
        ind = findall(!isfinite, dxpinv)
        if !isempty(ind)
            y[i] = px[ind[1]]
        else
            y[i] = (pxw*dxpinv)[1]
        end

        # Compute the sum in the first-kind barycentric formula for q.
        dxqinv = 1.0 ./ (xv[i] .- vec(xq))
        ind = findall(!isfinite, dxqinv)
        if !isempty(ind)
            y[i] = y[i] / qx[ind[1]]
        else
            y[i] = y[i] / (qxw*dxqinv)[1]
        end
    end

    # Evaluate node polynomial for p.
    llp = xv .- adjoint(vec(xp))
    lp = vec(prod(llp; dims = 2))
    if mtrue(.!isfinite.(lp))
        lp = exp.(vec(sum(mlog(llp); dims = 2)))
    end
    lp[lp.==0] .= 1

    # Evaluate node polynomial for q.
    llq = xv .- adjoint(vec(xq))
    lq = vec(prod(llq; dims = 2))
    if mtrue(.!isfinite.(lq))
        lq = exp.(vec(sum(mlog(llq); dims = 2)))
    end
    lq[lq.==0] .= 1

    # Multiply by ratio of node polynomials and reshape if needed.
    out = vec(y) .* lp ./ lq
    out = narrowreal(out)
    scalarx && return out[1]
    return reshape(out, size(xa))
end
