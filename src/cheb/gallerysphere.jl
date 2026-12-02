# Port of the numerical branches of +cheb/gallerysphere.m.

const _CHEB_GALLERYSPHERE_NAMES = (
    "football", "jet", "soccerball", "deathstar", "vortices", "gaussian",
    "reprodkern", "geomag", "peaks", "neamtu", "randn", "moire", "stripes", ":)",
)

"""
    f = cheb.gallerysphere([name])
    f, fa = cheb.gallerysphere([name]; nargout=2)

Return a SphereFun example. With `nargout=2`, also return its construction
function or, for examples produced by SphereFun operations, the constructed
SphereFun. Omit `name` to choose one at random.

Available names are `football` and `soccerball` (icosahedral pattern),
`deathstar`, `vortices` (two antipodal vortices), `gaussian` (centered at
Gauss's birthplace), `reprodkern` (spherical harmonic reproducing kernel),
`geomag` (IGRF-12 radial geomagnetic field), `peaks`, `neamtu` (spline test
function), `randn` (Gaussian coefficients at a single harmonic degree),
`moire` (waves from two point sources), `stripes`, `jet`, and `:)`.
"""
function gallerysphere(name::Union{AbstractString,Symbol} = rand(_CHEB_GALLERYSPHERE_NAMES);
                       nargout::Int = 1)
    name = lowercase(String(name))
    if name == "football" || name == "soccerball"
        f = Chebfun.spherefun_sphharm(6, 0) + msqrt(14/11)*Chebfun.spherefun_sphharm(6, 5)
        fa = f
    elseif name == "deathstar"
        fa = (x, y, z) -> @. -(mexp(-30*((y+msqrt(3)/2)^2 + x^2 + (z-1/2)^2)) + mexp(-100*z^2))
        f = Chebfun.spherefun(fa)
    elseif name == "vortices"
        rho = th -> 3*sin(th)
        w = th -> (3*msqrt(2)/2*inv(mcosh(rho(th)))^2*mtanh(rho(th)))/(rho(th)+eps())
        fa = (lam, th) -> @. -mtanh(rho(th)/5*sin(lam-20*w(th)))
        f = Chebfun.spherefun(fa)
    elseif name == "gaussian"
        coords = [10.516667, 52.266667]/180*pi
        xc, yc, zc = _cheb_sph2cart(coords...)
        fa = (x, y, z, xc, yc, zc) -> @. mexp(-20*((x-xc)^2 + (y-yc)^2 + (z-zc)^2))
        f = Chebfun.spherefun((x, y, z) -> fa(x, y, z, xc, yc, zc))
    elseif name == "reprodkern"
        x0, y0, z0 = -1/msqrt(3), -1/msqrt(3), 1/msqrt(3)
        lam0 = atan(y0, x0)
        th0 = pi/2 - atan(z0, mhypot(x0, y0))
        deg = 20
        pl = legpoly(0:deg, [-1, 1])
        c = (2 .* collect(0:deg) .+ 1) ./ 4 ./ pi
        f = Chebfun.spherefun((lam, th) -> _cheb_sphRPK(lam, th, lam0, th0, pl, c))
        fa = f
    elseif name == "geomag"
        f = _cheb_geomag()
        fa = f
    elseif name == "peaks"
        fa = _cheb_geopeaks
        f = Chebfun.spherefun(fa)
    elseif name == "neamtu"
        fa = (x, y, z) -> @. 1 + mpower(x, 8) + mexp(2*mpower(y, 3)) + mexp(2*z^2) + 10*x*y*z
        f = Chebfun.spherefun(fa)
    elseif name == "randn"
        f = Chebfun.randnfunsphere(0.079, "monochromatic")
        fa = f
    elseif name == "moire"
        fa, omega = _cheb_moire()
        f = Chebfun.spherefun((x, y, z) -> fa(x, y, z, omega))
    elseif name == "stripes"
        fa = (x, y, z) -> @. (1 + cos(10*pi*x))*mexp(-mexp(-20*z)) +
                          (1 - cos(10*pi*x))*mexp(-mexp(20*z))
        f = Chebfun.spherefun(fa)
    elseif name == "jet"
        fa = Chebfun.spherefun((lam, th) -> @. sin(th-(pi/4+0.01*cos(12*lam))) *
            mexp(-300*(1-cos(th-(pi/4+0.01*cos(12*lam))))))
        f = Chebfun.spherefun(fa)
    elseif name == ":)"
        fa = (x, y, z) -> @. mexp(-20*(4*(x+cos(pi/6)*sin(pi/4))^2 + 4*(y+sin(pi/6)*sin(pi/4))^2 + (z-cos(pi/4))^2)) +
                          mexp(-20*(4*(x+cos(-pi/6)*sin(pi/4))^2 + 4*(y+sin(-pi/6)*sin(pi/4))^2 + (z-cos(pi/4))^2)) +
                          9*mexp(-100*((x+1)^2 - x*z + (z-1/2)^2 - 1/10)^2)
        f = Chebfun.spherefun(fa)
    else
        cheb_error("CHEB:GALLERYSPHERE:unknown:unknownFunction", "Unknown function.")
    end
    return nargout > 1 ? (f, fa) : f
end

# Reproducing kernel with Legendre polynomials pl and the weights c.
function _cheb_sphRPK(lam, th, lam0, th0, pl, c)
    t = cos(lam)*sin(th)*cos(lam0)*sin(th0) +
        sin(lam)*sin(th)*sin(lam0)*sin(th0) + cos(th)*cos(th0)
    return msum(c .* vec(pl(t)))
end

function _cheb_geomag()
    # Spherical harmonic coefficients for the IGRF-12 2015 geomagnetic model.
    c = [-29442.0, -1501.0, 4797.1, -2445.1, 3012.9, -2845.6, 1676.7,
         -641.9, 1350.7, -2352.3, -115.3, 1225.6, 244.9, 582.0, -538.4,
         907.6, 813.7, 283.3, 120.4, -188.7, -334.9, 180.9, 70.4, -329.5,
         -232.6, 360.1, 47.3, 192.4, 197.0, -140.9, -119.3, -157.5, 16.0,
         4.1, 100.2, 70.0, 67.7, -20.8, 72.7, 33.2, -129.9, 58.9, -28.9,
         -66.7, 13.2, 7.3, -70.9, 62.6, 81.6, -76.1, -54.1, -6.8, -19.5,
         51.8, 5.7, 15.0, 24.4, 9.4, 3.4, -2.8, -27.4, 6.8, -2.2, 24.2, 8.8,
         10.1, -16.9, -18.3, -3.2, 13.3, -20.6, -14.6, 13.4, 16.2, 11.7,
         5.7, -15.9, -9.1, -2.0, 2.1, 5.4, 8.8, -21.6, 3.1, 10.8, -3.3, 11.8,
         0.7, -6.8, -13.3, -6.9, -0.1, 7.8, 8.7, 1.0, -9.1, -4.0, -10.5, 8.4,
         -1.9, -6.3, 3.2, 0.1, -0.4, 0.5, 4.6, -0.5, 4.4, 1.8, -7.9, -0.7,
         -0.6, 2.1, -4.2, 2.4, -2.8, -1.8, -1.2, -3.6, -8.7, 3.1, -1.5, -0.1,
         -2.3, 2.0, 2.0, -0.7, -0.8, -1.1, 0.6, 0.8, -0.7, -0.2, 0.2, -2.2,
         1.7, -1.4, -0.2, -2.5, 0.4, -2.0, 3.5, -2.4, -1.9, -0.2, -1.1, 0.4,
         0.4, 1.2, 1.9, -0.8, -2.2, 0.9, 0.3, 0.1, 0.7, 0.5, -0.1, -0.3, 0.3,
         -0.4, 0.2, 0.2, -0.9, -0.9, -0.1, 0.0, 0.7, 0.0, -0.9, -0.9, 0.4,
         0.4, 0.5, 1.6, -0.5, -0.5, 1.0, -1.2, -0.2, -0.1, 0.8, 0.4, -0.1,
         -0.1, 0.3, 0.4, 0.1, 0.5, 0.5, -0.3, -0.4, -0.4, -0.3, -0.8]
    # Vertical component of the magnetic field.
    f = 0*Chebfun.spherefun_sphharm(0, 0)
    k = 1
    for l in 1:13
        f = f + -(l+1)*msqrt(4*pi/(2*l+1))*c[k]*Chebfun.spherefun_sphharm(l, 0)
        k = k + 1
        for m in 1:l
            f = f - (-1)^m*(l+1)*msqrt(4*pi/(2*l+1)) *
                    (c[k]*Chebfun.spherefun_sphharm(l, m) +
                     c[k+1]*Chebfun.spherefun_sphharm(l, -m))
            k = k + 2
        end
    end
    return f
end
