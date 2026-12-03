# Port of the numerical part of +cheb/choreo.m.

"""
    q = cheb.choreo(n, w, z)

Compute a planar choreography of the `n`-body problem with angular velocity
`w`. The bodies share one `2π`-periodic orbit, returned as a complex
trigonometric ChebFun. Supply the initial orbit as a vector `z` of complex
samples at equispaced points on `[0, 2π)`.

The computation uses trigonometric interpolation and BFGS minimization of
the action with its analytic gradient. The solver checks convergence using
the gradient norm. If the line search stalls, issue a warning and return
the last iterate. See Montanelli and Gushterov,
*Computing planar and spherical choreographies*, SIADS 15 (2016).
"""
function choreo(n::Integer, w::Real, z::AbstractVector)
    dom = [0, 2*pi]
    N = 15*n
    phase = _cheb_orbitphase(N)
    c0 = _cheb_initialorbit(z, dom, N) .* [phase; phase]
    c = _cheb_bfgs(c -> _cheb_actiongradeval(c, n, w; nargout=2), c0)

    c = phase .* (c[1:N] + im*c[N+1:2*N])
    c[1+N÷2] = 0
    return chebfun(c, dom, "coeffs", "trig")
end

# The centered coefficient constructor shifts the orbit by π. Optimize
# in that phase so the action samples the same grid as the returned orbit.
_cheb_orbitphase(N) = [isodd(k) ? -1 : 1 for k in -N÷2:(N-1)÷2]

function _cheb_initialorbit(z, dom, N)
    q0 = chebfun(z, dom, "trig")
    q0 = chebfun(q0, dom, N, "trig")
    c0 = vec(trigcoeffs(q0))
    return [real(c0); imag(c0)]
end

# ACTIONGRADEVAL: action and optionally its gradient in the plane.
function _cheb_actiongradeval(c, n, w=0; nargout::Int=1)
    N = length(c)÷2
    u = c[1:N]
    v = c[N+1:end]
    c = u + im*v
    k = collect(-N÷2:(N-1)÷2)
    t, s = trigpts(N, [0, 2*pi]; nargout=2)
    tk = t*k'

    # Action.
    c = mexp(im*k*collect(0:n-1)'*2*pi/n) .* c
    vals = mifft(N*c)
    dc = im*k .* c[:, 1]
    if iseven(N)
        dc[1] = 0
    end
    dvals = mifft(N*dc)
    K = abs.(dvals+im*w*vals[:, 1]).^2
    U = zeros(N)
    for i in 2:n
        U = U - 1 ./ abs.(vals[:, 1]-vals[:, i])
    end
    A = (n/2)*dot(s, K-U)

    nargout <= 1 && return A
    G = zeros(2*N)
    cos_tk = cos.(tk)
    sin_tk = sin.(tk)
    for j in 1:n-1
        phase = k'*j*2*pi/n
        a = (1 .- cos.(phase)).*cos_tk + sin.(phase).*sin_tk
        b = (-1 .+ cos.(phase)).*sin_tk + sin.(phase).*cos_tk
        au_bv = a*u + b*v
        bu_av = -b*u + a*v
        f = au_bv.^2 + bu_av.^2
        df = 2*(au_bv.*a + bu_av.*(-b))
        G[1:N] = G[1:N] - (n/4)*(df ./ mpower(f, 3/2))'*s
        df = 2*(au_bv.*b + bu_av.*a)
        G[N+1:2*N] = G[N+1:2*N] - (n/4)*(df ./ mpower(f, 3/2))'*s
    end
    if iseven(N)
        G = G + 2*pi*n*[w; k[2:end].+w; w; k[2:end].+w].^2 .* [u; v]
    else
        G = G + 2*pi*n*[k.+w; k.+w].^2 .* [u; v]
    end
    return A, G
end

# Inverse BFGS with Fletcher's bracketed line search (Practical Methods of
# Optimization, §2.6), as used by the MATLAB quasi-Newton solver.
function _cheb_bfgs(actiongradeval, c)
    A, G = actiongradeval(c)
    if !(A isa Real && eltype(G) <: Real && isfinite(A) && all(isfinite, G))
        throw(ArgumentError("The initial orbit must have a finite real action and gradient."))
    end
    gnorm = norm(G, Inf)
    gnorm <= 1e-6 && return c
    gtol = 1e-6*(1 + gnorm)
    H = Matrix{Float64}(I, length(c), length(c))
    for iteration in 1:400
        p = -H*G
        slope = dot(G, p)
        # A positive definite inverse Hessian gives a descent direction.
        if slope >= 0
            H = Matrix{Float64}(I, length(c), length(c))
            p = -G
            slope = -dot(G, G)
        end
        # Limit the first displacement to one in coefficient infinity norm.
        alpha = iteration == 1 ? min(1.0, inv(norm(p, Inf))) : 1.0
        step = _cheb_bfgs_step(actiongradeval, c, A, slope, p, alpha)
        if step === nothing || first(step) == c
            cheb_warn("CHEB:choreo:lineSearch", "Choreography line search could not find a decreasing step.")
            break
        end
        cnew, Anew, Gnew = step

        if norm(Gnew, Inf) <= gtol
            return cnew
        end
        s = cnew - c
        y = Gnew - G
        curvature = dot(y, s)
        if curvature > 0
            if iteration == 1
                # Scale the initial inverse Hessian using the first secant pair.
                H *= curvature/dot(y, y)
            end
            # Apply the two factors of the inverse BFGS update as rank-one
            # products. Add the secant term after those products to retain it
            # when the new curvature is much larger than the initial estimate.
            scaled = s/curvature
            H -= (H*y)*scaled'
            H -= scaled*(y'*H)
            H += scaled*s'
        end
        c, A, G = cnew, Anew, Gnew
    end
    return c
end

function _cheb_bfgs_step(actiongradeval, c, A, slope, p, alpha)
    # The first endpoint is the best trial that satisfies sufficient decrease.
    # The other endpoint can lie on either side once a minimum is bracketed.
    lower = (0.0, A, slope)
    upper = nothing
    best = nothing
    for attempt in 1:40
        cnew = c + alpha*p
        Anew, Gnew = actiongradeval(cnew)
        gnew = eltype(Gnew) <: Real ? dot(Gnew, p) : NaN
        valid = Anew isa Real && isfinite(Anew) && isfinite(gnew)
        # A steep direction can move the coefficients even when alpha is below eps.
        # Retain a decreasing trial at that scale, as in fminunc's line search.
        if valid && alpha <= eps() && Anew < A
            return cnew, Anew, Gnew
        end
        trial = (alpha, valid ? Anew : Inf, gnew)
        if !valid || Anew > A + 0.01*alpha*slope || Anew >= lower[2]
            upper = trial
        else
            best = (cnew, Anew, Gnew)
            abs(gnew) <= -0.9*slope && return best
            if upper === nothing && gnew < 0
                # Extrapolate by one to nine times the last step increment.
                alpha = _cheb_bfgs_trial(lower, trial, 2.0, 10.0)
                lower = trial
                continue
            end
            if gnew*(alpha-lower[1]) >= 0
                upper = lower
            end
            lower = trial
        end
        abs(upper[1] - lower[1]) <= eps(alpha) && break
        alpha = _cheb_bfgs_trial(lower, upper, 0.1, 0.5)
    end
    return best
end

# Minimize the cubic Hermite model on the safeguarded interval. In the
# normalized coordinate, the two interpolation points lie at 0 and 1.
function _cheb_bfgs_trial(left, right, tmin, tmax)
    a, fa, ga = left
    b, fb, gb = right
    d = b - a
    isfinite(fb) || return a + d*tmax
    ga *= d
    gb *= d
    delta = fb - fa
    q = 3*delta - 2*ga - gb
    r = ga + gb - 2*delta
    model(t) = t*(ga + t*(q + t*r))
    t = model(tmin) < model(tmax) ? tmin : tmax
    disc = q^2 - 3*r*ga
    if isfinite(disc) && disc >= 0
        root = msqrt(disc)
        # Use the form that avoids cancellation in the numerator.
        tcrit = q >= 0 ? -ga/(q + root) : (root - q)/(3*r)
        if tmin < tcrit < tmax && model(tcrit) < model(t)
            t = tcrit
        end
    end
    return a + d*t
end
