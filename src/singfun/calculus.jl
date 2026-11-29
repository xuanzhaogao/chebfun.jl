# Calculus with SINGFUNs.  Ports of @singfun/sum.m, cumsum.m, diff.m,
# fracInt.m, innerProduct.m and qr.m.

# MATLAB beta(z, w) = exp(betaln(z, w)) with betaln = gammaln(z) + gammaln(w)
# - gammaln(z + w) (toolbox/matlab/specfun/beta.m, betaln.m).
_sf_mbeta(z, w) = mexp(loggamma(z) + loggamma(w) - loggamma(z + w))

"""
Modified Jacobi moments  M_r = int_{-1}^1 (1+x)^a (1-x)^b T_r(x) dx,
r = 0..n-1 (the moments in @singfun/sum.m and the subfunction
`computeWeights` of @singfun/chebcoeffs.m).
"""
function _singfun_jacobiMoments(a, b, n::Integer)
    if b - a == 0
        # Same exponents at both ends: closed form of the Gegenbauer moments.
        r = a + 0.5
        m0 = gamma(r + 0.5) * sqrt(pi) / gamma(r + 1)
        k = 1:floor(Int, (n - 1) / 2)
        # Even modified moments (the odd moments vanish due to parity):
        m = m0 .* [1.0; cumprod((k .- r .- 1) ./ (k .+ r))]
        M = zeros(n)
        M[1:2:n] = m
        M[2:2:n] .= 0
    else
        # The general case:
        c1 = a + 1
        c2 = b + 1
        c3 = a + b + 1
        c4 = c1 + c2
        c5 = a - b
        c0 = fdpow(2.0, c3) * _sf_mbeta(c1, c2)
        # Sister Celine's three-term recurrence:
        M = zeros(n)
        M[1] = 1
        if n > 1
            M[2] = c5 / c4
            for j in 3:n
                M[j] = (2 * c5 * M[j-1] + (j - 2 - c4) * M[j-2]) / (c3 + j - 1)
            end
        end
        M = c0 .* M
    end
    return M
end

# Gauss-Jacobi nodes and weights from the top-level `jacpts` (which may or
# may not take an `nargout` keyword).
function _sf_jacpts(n, a, b)
    out = hasmethod(jacpts, Tuple{Int,Float64,Float64}, (:nargout,)) ?
          jacpts(n, a, b; nargout = 2) : jacpts(n, a, b)
    return out[1], out[2]
end

"""
    sum(f::SingFun)

Port of @singfun/sum.m: definite integral of `f` over [-1, 1], computed with
Clenshaw-Curtis-Jacobi moments (Gegenbauer moments for equal exponents,
Sister Celine's recurrence otherwise).  Divergent integrals give +-Inf or
NaN.  Returns a scalar.
"""
function sum(f::SingFun)
    exps = f.exponents
    # Trivial cases:
    if all(exps .== 0)
        # No exponents: integrate the smooth part.
        return _sf_scalar(sum(f.smoothPart))

    elseif all(exps .<= -1)
        # The integral is divergent or NaN.
        lv = _sf_scalar(get(f.smoothPart, :lval))
        rv = _sf_scalar(get(f.smoothPart, :rval))
        if isreal(f)
            sl = sign(real(lv))
            sr = sign(real(rv))
            out = (sl == sr) ? sl * Inf : NaN
        else
            rsl = sign(real(lv))
            rsr = sign(real(rv))
            isl = sign(imag(lv))
            isr = sign(imag(rv))
            out = ((rsl == rsr) && (isl == isr)) ? complex(Inf, Inf) : NaN
        end
        return out

    elseif any(exps .<= -1)
        # The integral is divergent when one of the exponents is <= -1.
        lv = _sf_scalar(get(f.smoothPart, :lval))
        rv = _sf_scalar(get(f.smoothPart, :rval))
        ind = exps .<= -1
        if isreal(f)
            s = [sign(real(lv)), sign(real(rv))]
            out = Inf .* s[ind]
        else
            rs = [sign(real(lv)), sign(real(rv))]
            is = [sign(imag(lv)), sign(imag(rv))]
            # The real part:
            realPart = 0.0
            if any(rs .!= 0)
                realPart = Inf .* rs[ind]
            end
            # The "imaginary" part (as in MATLAB, this is not multiplied by 1i):
            imagPart = 0.0
            if any(is .!= 0)
                imagPart = Inf .* is[ind]
            end
            out = realPart .+ imagPart
        end
        return _sf_scalar(out)
    end

    # The non-trivial case:
    if f.smoothPart isa ChebTech
        # Clenshaw-Curtis-Jacobi moments times the Chebyshev coefficients:
        n = length(f)
        M = _singfun_jacobiMoments(exps[1], exps[2], n)
        coeffs = get(f, :coeffs)
        out = transpose(M) * coeffs
        return _sf_scalar(out)
    else
        # Gauss-Jacobi quadrature for other techs:
        n = 1000
        x, w = _sf_jacpts(ceil(Int, n / 2) + 1, exps[2], exps[1])
        return transpose(vec(w)) * vec(feval(f.smoothPart, x))
    end
end

"""
    cumsum(f::SingFun, dim=1)

Port of @singfun/cumsum.m: indefinite integral of `f` with the constant of
integration chosen so that the result vanishes at -1 (when finite there).
For singularities at both endpoints the result is a 2-vector of ONEFUNs on
[-1, 0] and [0, 1] (the MATLAB cell output), each represented on [-1, 1].
Logarithmic terms are not supported.
"""
function cumsum(f::SingFun, dim::Integer = 1)
    if dim != 1
        cheb_error("CHEBFUN:SINGFUN:cumsum:noSupport",
                   "SINGFUN does not support array-valued objects.")
    end
    if issmooth(f)
        # No exponents.  Integrate the smooth part:
        return cumsum(f.smoothPart)
    elseif !all(f.exponents .!= 0)
        # One fractional pole or one pole, or one root:
        return _singfun_singIntegral(f)
    elseif all(f.exponents .!= 0)
        # Singularities at both endpoints: introduce a breakpoint at 0.
        fr = restrict(f, [-1.0, 0.0, 1.0])
        g1 = _singfun_singIntegral(fr[1]) / 2
        g2 = _singfun_singIntegral(fr[2]) / 2
        # Adjust the second piece:
        rVal = _sf_scalar(get(g1, :rval))
        g2 = plus(g2, rVal)
        return OneFun[g1, g2]
    else
        cheb_error("CHEBFUN:SINGFUN:cumsum:noSupport",
                   "CUMSUM() does not support the given case.")
    end
end

# Port of the subfunction singIntegral of @singfun/cumsum.m (Hale & Olver):
# SINGFUN representation of the indefinite integral of a SINGFUN with a
# singularity at one end only.
function _singfun_singIntegral(f::SingFun)
    if !(f.smoothPart isa ChebTech)
        cheb_error("CHEBFUN:SINGFUN:cumsum:noSupport",
                   "CUMSUM() does not support a singfun with the current type of smoothPart.")
    end

    # Flip f so that the singularity is at the left end of the domain.
    flip = false
    if f.exponents[2] != 0
        f = flipud(f)
        flip = true
    end

    exps = copy(f.exponents)
    s = f.smoothPart
    T = typeof(s)

    # The order of the singularity, negated, and its rounded integer [a]:
    a = -exps[1]
    ra = max(mround(Int, a), 1)

    # Compute (x+1)*s:
    xs = times(make(T, x -> x + 1), s)

    # Pad xs so that its length is at least ra+3:
    N = length(xs) - 1
    oldN = N
    if N < ra + 2
        N = ra + 2
        xs = prolong(xs, N + 1)
    end

    # The coefficients of xs:
    aa = collect(vec(xs.coeffs))

    # The recurrence for the coefficients c_k of u' (solved by substitution):
    c = zeros(eltype(aa), N)
    c[N] = 2 * aa[N+1] / (1 - a / N)
    c[N-1] = 2 * (aa[N] - c[N]) / (1 - a / (N - 1))
    for k in (N-2):-1:(ra+1)
        c[k] = 2 * (aa[k+1] - c[k+1] - c[k+2] * 0.5 * (1 + a / k)) / (1 - a / k)
    end

    # Compute Cm:
    Cm = 2.0^(ra - 1) * (aa[ra+1] - c[ra+1] - c[ra+2] * (1 + a / ra) / 2)

    # The smoothfun representation of (x+1)^[a]:
    xa = make(T, x -> fdpow(x + 1, Float64(ra)))

    # Intermediate results:
    xac = vec(xa.coeffs)
    aa[1:ra+1] = aa[1:ra+1] .- Cm .* reverse(xac)

    # The rest of the coefficients c_k:
    for k in (ra-1):-1:1
        c[k] = 2 * (aa[k+1] - c[k+1] - c[k+2] * 0.5 * (1 + a / k)) / (1 - a / k)
    end

    # Chebyshev coefficients of u from those of u':
    kk = collect(1:N)
    c = 0.5 .* c
    dd1 = c ./ kk
    dd2 = -c[3:end] ./ kk[1:end-2]
    cc = [zero(eltype(c)); dd1 .+ [dd2; 0; 0]]

    # Choose the first coefficient so that u(-1) = (x+1)*f(-1) = 0:
    cc[1] = sum(cc[2:2:end]) - sum(cc[3:2:end])

    # Remove the padding:
    if N > oldN + 2
        cc = cc[1:oldN+2]
    end

    # Drop the trailing zero coefficients:
    ind = findlast(!=(0), cc)
    cc = ind === nothing ? zeros(eltype(cc), 1) : cc[1:ind]

    # u as a smoothfun:
    u = make(T, ValsCoeffs(nothing, cc))

    # The SINGFUN of the solution:
    g = singfun()
    tol = eps() * _sf_scalar(get(f, :vscale))
    if abs(ra - a) > tol
        # No log term: fractional poles, fractional roots, or integer roots.
        CM = Cm / (ra - a)
        if iszero(u) && abs(CM) > tol * _sf_scalar(vscale(f.smoothPart))
            g.smoothPart = make(T, x -> CM + 0 * x)
            g.exponents = [ra - a, 0.0]
        elseif !iszero(u) && abs(CM) < tol
            g.smoothPart = u
            g.exponents = exps
            g = extractBoundaryRoots(g, reshape([1.0, 0.0], 2, 1))[1]
        else
            # Both terms are non-trivial:
            g.smoothPart = plus(u, CM * xa)
            g.exponents = exps
            g = extractBoundaryRoots(g, reshape([1.0, 0.0], 2, 1))[1]
        end
    elseif abs(Cm) < tol
        # No log term: fractional poles with non-constant smooth part.
        g.smoothPart = u
        g.exponents = exps
        g = extractBoundaryRoots(g, reshape([1.0, 0.0], 2, 1))[1]
    else
        # Log term: integer poles with constant or non-constant smooth part.
        cheb_error("CHEBFUN:SINGFUN:cumsum:noLog",
                   "cumsum does not support the case in which the indefinite integral has a logarithmic term.")
    end

    # Flip back so that the singularity is on the right:
    if flip
        g = uminus(flipud(g))
    end

    # If g is not blowing up, ensure g(-1) == 0:
    if g.exponents[1] >= 0
        gg = g
        g = with_warnings_off(() -> minus(gg, get(gg, :lval)),
                              "CHEBFUN:SINGFUN:plus:exponentDiff")
    end
    return g
end

"""
    diff(f::SingFun, k=1, dim=1)

Port of @singfun/diff.m: k-th derivative of `f`.  Returns a SMOOTHFUN if the
result has no singular factors.
"""
function diff(f::SingFun, k = 1, dim = nothing)
    if dim !== nothing && dim != 1
        cheb_warn("CHEBFUN:SINGFUN:diff:noSupport",
                  "SINGFUN does not support array-valued objects.")
    end
    if _isemptyval(k)
        k = 1
    elseif k == 0
        return f
    end
    if isempty(f)
        return f
    end

    # Differentiate k times (product rule for the singular factors):
    while k > 0
        k = k - 1
        s = copy(f)
        s.smoothPart = diff(s.smoothPart)
        if f.exponents[1] != 0
            # Derivative of the (1+x)^a factor:
            t = copy(f)
            t.smoothPart = t.smoothPart * t.exponents[1]
            t.exponents = [t.exponents[1] - 1, t.exponents[2]]
            s = s + t
        end
        if f.exponents[2] != 0
            # Derivative of the (1-x)^b factor:
            u = copy(f)
            u.smoothPart = u.smoothPart * (-u.exponents[2])
            u.exponents = [u.exponents[1], u.exponents[2] - 1]
            s = s + u
        end
        f = s
    end

    # Return a SMOOTHFUN if the result is smooth:
    if f isa SingFun && issmooth(f)
        f = f.smoothPart
    end
    return f
end

"""
    fracInt(f::SingFun, mu)

Port of @singfun/fracInt.m: fractional integral of order `mu` (only for `f`
smooth at the right boundary).
"""
function fracInt(f::SingFun, mu)
    # Simplify the exponents:
    f = simplifyExponents(f)
    exps = f.exponents
    if exps[2] != 0
        cheb_error("CHEBFUN:SINGFUN:fracInt:exponents",
                   "FRACINT(F, MU) currently only supports the situation when F is smooth at the right boundary.")
    end
    g = copy(f)
    g.smoothPart = fracInt(f.smoothPart, mu, exps[1])
    g.exponents = f.exponents .+ [mu, 0]
    if exps[1] != 0
        g = simplifyExponents(g)
    end
    if !any(g.exponents .!= 0)
        g = g.smoothPart
    end
    return g
end

"""
    innerProduct(f, g)

Port of @singfun/innerProduct.m: the L2 inner product `int conj(f) g` of two
ONEFUNs (at least one a SINGFUN) over [-1, 1].  Returns a scalar (an m x n
matrix for array-valued SMOOTHFUN arguments; `[]` for empty input).
"""
function _singfun_innerProduct(f, g)
    if isempty(f) || isempty(g)
        return Float64[]
    end
    m = size(f, 2)
    n = size(g, 2)
    cf = conj(f)
    out = zeros(ComplexF64, m, n)
    for j in 1:m
        fj = extractColumns(cf, j)          # jth column of f.
        for k in 1:n
            gk = extractColumns(g, k)       # kth column of g.
            out[j, k] = _sf_scalar(sum(times(fj, gk)))
        end
    end
    out = narrowreal(out)
    return (m == 1 && n == 1) ? out[1] : out
end
innerProduct(f::SingFun, g::SingFun) = _singfun_innerProduct(f, g)
for T in (:SmoothFun, :ChebTech, :ChebTech1, :ChebTech2, :TrigTech)
    @eval innerProduct(f::SingFun, g::$T) = _singfun_innerProduct(f, g)
    @eval innerProduct(f::$T, g::SingFun) = _singfun_innerProduct(f, g)
end

"""
    qr(f::SingFun, outputFlag=nothing, methodFlag=nothing; nargout=1)

Port of @singfun/qr.m: `f / norm(f)`.  `nargout=2` returns `(Q, R)`,
`nargout=3` returns `(Q, R, E)` with `E = 1`.
"""
function qr(f::SingFun, outputFlag = nothing, methodFlag = nothing; nargout::Int = 1)
    R = sqrt(innerProduct(f, f))
    if isinf(R)
        cheb_error("CHEBFUN:SINGFUN:qr:infNorm",
                   "The L^2 norm of the input SINGFUN is infinite.")
    end
    Q = mrdivide(f, R)
    E = 1
    if nargout <= 1
        return Q
    elseif nargout == 2
        return Q, R
    end
    return Q, R, E
end
