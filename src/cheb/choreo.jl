# Port of the numerical part of +cheb/choreo.m.

"""
    q = cheb.choreo(n, w, z)

Compute a planar choreography of the `n`-body problem with angular velocity
`w`. The bodies share one `2π`-periodic orbit, returned as a complex
trigonometric ChebFun. Supply the initial orbit as a vector `z` of complex
samples at equispaced points on `[0, 2π)`.

The computation uses trigonometric interpolation and BFGS minimization of
the action with its analytic gradient. See Montanelli and Gushterov,
*Computing planar and spherical choreographies*, SIADS 15 (2016).
"""
function choreo(n::Integer, w::Real, z::AbstractVector)
    dom = [0, 2*pi]
    N = 15*n
    c0 = _cheb_initialorbit(z, dom, N)
    c = _cheb_bfgs(c -> _cheb_actiongradeval(c, n, w; nargout=2), c0)

    c = c[1:N] + im*c[N+1:2*N]
    c[1+N÷2] = 0
    return chebfun(c, dom, "coeffs", "trig")
end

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

# Inverse BFGS with a bracketed Wolfe line search, using cubic interpolation
# inside the bracket. This implements the quasi-Newton method used by both
# choreography scripts without relying on the MATLAB Optimization Toolbox.
function _cheb_bfgs(actiongradeval, c)
    A, G = actiongradeval(c)
    if !(A isa Real && eltype(G) <: Real && isfinite(A) && all(isfinite, G))
        throw(ArgumentError("The initial orbit must have a finite real action and gradient."))
    end
    H = Matrix{Float64}(I, length(c), length(c))
    for iteration in 1:400
        norm(G, Inf) <= 1e-6 && break
        p = -H*G
        slope = dot(G, p)
        # A positive definite inverse Hessian gives a descent direction.
        if slope >= 0
            H = Matrix{Float64}(I, length(c), length(c))
            p = -G
            slope = -dot(G, G)
        end
        step = _cheb_bfgs_step(actiongradeval, c, A, slope, p)
        step === nothing && break
        cnew, Anew, Gnew = step

        s = cnew - c
        # A short step can precede further decrease in the action.
        all(iszero, s) && break
        y = Gnew - G
        curvature = dot(y, s)
        if curvature > 0
            Hy = H*y
            H += ((curvature + dot(y, Hy))/curvature^2)*(s*s') -
                 (Hy*s' + s*Hy')/curvature
        end
        c, A, G = cnew, Anew, Gnew
    end
    return c
end

function _cheb_bfgs_step(actiongradeval, c, A, slope, p)
    lo, Alo, glo = 0.0, A, slope
    hi, Ahi, ghi = Inf, Inf, NaN
    alpha = 1.0
    best = nothing
    for attempt in 1:40
        cnew = c + alpha*p
        Anew, Gnew = actiongradeval(cnew)
        gnew = eltype(Gnew) <: Real ? dot(Gnew, p) : NaN
        if Anew isa Real && isfinite(Anew) && isfinite(gnew) && Anew <= A + 1e-4*alpha*slope
            best = (cnew, Anew, Gnew)
            gnew >= 0.9*slope && return best
            lo, Alo, glo = alpha, Anew, gnew
        else
            hi, Ahi, ghi = alpha, Anew isa Real ? Anew : Inf, gnew
        end
        if isinf(hi)
            alpha *= 2
        else
            # Minimum of the cubic interpolant through values and slopes.
            d = hi - lo
            d <= eps(alpha) && break
            a = glo + ghi - 3*(Ahi-Alo)/d
            disc = a^2 - glo*ghi
            alpha = (lo+hi)/2
            if isfinite(disc) && disc >= 0
                b = msqrt(disc)
                trial = hi - d*(ghi+b-a)/(ghi-glo+2*b)
                if isfinite(trial)
                    alpha = clamp(trial, lo+0.1*d, hi-0.1*d)
                end
            end
        end
    end
    return best
end
