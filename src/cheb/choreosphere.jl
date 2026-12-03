# Port of the numerical part of +cheb/choreosphere.m.

"""
    q = cheb.choreosphere(n, R, w, z)
    q, xyz = cheb.choreosphere(n, R, w, z; nargout=2)

Compute a choreography of `n` bodies on a sphere of radius `R` rotating
with angular velocity `w`. Supply the initial orbit as a vector `z` of
complex stereographic samples at equispaced points on `[0, 2π)`. The
returned trigonometric ChebFun `q` represents the common orbit in the
stereographic plane. With `nargout=2`, also return a function `xyz(t)` that
maps the orbit back to Cartesian coordinates on the sphere.

The computation uses trigonometric interpolation, stereographic projection
and BFGS minimization with an analytic gradient. The solve can continue past
a small step to reach the gradient tolerance. See Montanelli and Gushterov,
*Computing planar and spherical choreographies*, SIADS 15 (2016).
"""
function choreosphere(n::Integer, R::Real, w::Real, z::AbstractVector; nargout::Int=1)
    dom = [0, 2*pi]
    N = 15*n
    c0 = _cheb_initialorbit(z, dom, N)
    # The spherical problem can take small steps while the gradient is
    # still large. Keep iterating while the line search can decrease the action.
    c = _cheb_bfgs(c -> _cheb_actiongradevalsphere(c, n, w, R; nargout=2), c0; step_tol=0.0)

    c = c[1:N] + im*c[N+1:2*N]
    q = chebfun(c, dom, "coeffs", "trig")
    return nargout > 1 ? (q, t -> _cheb_plane2sphere(q(t), R)) : q
end

# ACTIONGRADEVALSPHERE: action and optionally its gradient on the sphere.
function _cheb_actiongradevalsphere(c, n, w=0, R=2; nargout::Int=1)
    N = length(c)÷2
    u = c[1:N]
    v = c[N+1:end]
    c = u + im*v
    k = collect(-N÷2:(N-1)÷2)
    kz = iseven(N) ? [0; k[2:end]] : k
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
    v1 = abs.(vals[:, 1])
    U = zeros(N)
    for j in 2:n
        vj = abs.(vals[:, j])
        D = 2*R^2*abs.(vals[:, 1]-vals[:, j]) ./ (msqrt(R^2 .+ v1.^2).*msqrt(R^2 .+ vj.^2))
        U = U - (1/R)*(2*R^2 .- D.^2) ./ (D.*msqrt(4*R^2 .- D.^2))
    end
    K = (2*R^2*abs.(dvals+im*w*vals[:, 1]) ./ (R^2 .+ v1.^2)).^2
    A = narrowreal(dot(s*(n/2), K-U))

    nargout <= 1 && return A
    Gu = zeros(N)
    Gv = zeros(N)

    # Potential term.
    a0 = cos.(tk)
    b0 = -sin.(tk)
    a0u_b0v = a0*u + b0*v
    b0u_a0v = -b0*u + a0*v
    r0 = msqrt(R^2 .+ a0u_b0v.^2 + b0u_a0v.^2)
    dr0du = (a0u_b0v.*a0 + b0u_a0v.*(-b0)) ./ r0
    dr0dv = (a0u_b0v.*b0 + b0u_a0v.*a0) ./ r0
    for j in 1:n-1
        phase = k'*j*2*pi/n
        c = cos.(phase).*cos.(tk) - sin.(phase).*sin.(tk)
        d = -cos.(phase).*sin.(tk) - sin.(phase).*cos.(tk)
        cu_dv = c*u + d*v
        du_cv = -d*u + c*v
        # Keep the radius expression from MATLAB's actiongradevalsphere.
        r = msqrt(R^2 .+ cu_dv.^2 + (-d*u + d*v).^2)
        a = a0 - c
        b = b0 - d
        au_bv = a*u + b*v
        bu_av = -b*u + a*v
        f = au_bv.^2 + bu_av.^2
        sqrtf = msqrt(f)
        D = 2*R^2*sqrtf ./ (r0.*r)
        dr = (cu_dv.*c + du_cv.*(-d)) ./ r
        df = 2*(au_bv.*a + bu_av.*(-b))
        dD = 2*R^2*(df ./ (r0.*r.*(2*sqrtf)) -
                    dr0du ./ (r0.^2 .* r ./ sqrtf) - dr ./ (r0 .* r.^2 ./ sqrtf))
        Gu = Gu + n/(2*R)*(-8*R^4*dD ./ (D.^2 .* mpower(4*R^2 .- D.^2, 3/2)))'*s
        dr = (cu_dv.*d + du_cv.*c) ./ r
        df = 2*(au_bv.*b + bu_av.*a)
        dD = 2*R^2*(df ./ (r0.*r.*(2*sqrtf)) -
                    dr0dv ./ (r0.^2 .* r ./ sqrtf) - dr ./ (r0 .* r.^2 ./ sqrtf))
        Gv = Gv + n/(2*R)*(-8*R^4*dD ./ (D.^2 .* mpower(4*R^2 .- D.^2, 3/2)))'*s
    end

    # Kinetic term.
    g1 = (kz' .+ w).*cos.(tk)
    g2 = (kz' .+ w).*sin.(tk)
    g1u_g2v = g1*u - g2*v
    g2u_g1v = g2*u + g1*v
    g = g1u_g2v.^2 + g2u_g1v.^2
    h = (R^2 .+ a0u_b0v.^2 + b0u_a0v.^2).^2
    dg = 2*(g1u_g2v.*g1 + g2u_g1v.*g2)
    dh = (a0u_b0v.*a0 + b0u_a0v.*(-b0)) .* (4*msqrt(h))
    Gu = Gu + 2*R^4*n*((dg ./ h)'*s - (dh ./ (h.^2 ./ g))'*s)
    dg = 2*(g2u_g1v.*g1 + g1u_g2v.*(-g2))
    dh = (a0u_b0v.*b0 + b0u_a0v.*a0) .* (4*msqrt(h))
    Gv = Gv + 2*R^4*n*((dg ./ h)'*s - (dh ./ (h.^2 ./ g))'*s)
    return A, narrowreal([Gu; Gv])
end

# Inverse stereographic projection.
function _cheb_plane2sphere(z, R=1)
    absz2 = abs.(z).^2
    x1 = 2*R^2*real.(z) ./ (R^2 .+ absz2)
    x2 = 2*R^2*imag.(z) ./ (R^2 .+ absz2)
    x3 = R*(-R^2 .+ absz2) ./ (R^2 .+ absz2)
    return x1, x2, x3
end
