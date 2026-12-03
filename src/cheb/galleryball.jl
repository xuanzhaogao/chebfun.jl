# Port of the numerical branches of +cheb/galleryball.m.

const _CHEB_GALLERYBALL_NAMES = (
    "deathstar", "gaussian", "helmholtz", "moire", "peaks", "roundpeg",
    "solharm", "stripes", "wave",
)

"""
    f = cheb.galleryball([name])
    f, fa = cheb.galleryball([name]; nargout=2)

Return a BallFun example. With `nargout=2`, also return its construction
function or, for examples produced by BallFun operations, the constructed
BallFun. Omit `name` to choose one at random.
The `roundpeg` callback uses spherical coordinates `(r, λ, θ)`. The
other construction callbacks use Cartesian coordinates, with any extra
parameters following `(x, y, z)`.

Available names are `deathstar`, `gaussian` (centered at `(-0.5,0,0)`),
`helmholtz`, `moire` (waves from two point sources), `peaks`, `roundpeg`,
`solharm` (solid harmonic of degree 5 and order 3), `stripes`, and `wave`.
"""
function galleryball(name::Union{AbstractString,Symbol} = rand(_CHEB_GALLERYBALL_NAMES),
                     args...; nargout::Int = 1)
    name = lowercase(String(name))
    if name == "deathstar"
        fa = (x, y, z) -> @. -(mexp(-30*((y+msqrt(3)/2)^2 + x^2 + (z-1/2)^2)) + mexp(-25*z^2))
        f = ballfun(fa)
    elseif name == "gaussian"
        fa = (x, y, z, xc=nothing, yc=nothing, zc=nothing) -> @. mexp(-20*((x+0.5)^2 + y^2 + z^2))
        f = ballfun((x, y, z) -> fa(x, y, z))
    elseif name == "helmholtz"
        u = ballfun((x, y, z) -> -80*sin(10*x))
        bc = (lam, th) -> 10*cos(lam)*sin(th)*cos(10*cos(lam)*sin(th))
        f = helmholtz(u, msqrt(20), bc, 50, 50, 50, "neumann")
        fa = f
    elseif name == "moire"
        fa, omega = _cheb_moire()
        f = ballfun((x, y, z) -> fa(x, y, z, omega))
    elseif name == "peaks"
        fa = _cheb_geopeaks
        f = ballfun(fa)
    elseif name == "roundpeg"
        fa = (r, l, t) -> @. 1/(1+mpower(2*r, 100))
        f = ballfun(fa, "spherical")
    elseif name == "solharm"
        fa = ballfun_solharm(5, 3)
        f = fa
    elseif name == "stripes"
        fa = (x, y, z) -> @. sin(50*z) - x^2
        f = ballfun(fa)
    elseif name == "wave"
        fa = (x, y, z) -> @. cos(10*x+5*y)^2*(1-(x^2+y^2+z^2))
        f = ballfun(fa)
    else
        cheb_error("CHEB:GALLERYBALL:unknown:unknownFunction", "Unknown function.")
    end
    return nargout > 1 ? (f, fa) : f
end

# Cartesian coordinates of a point given its longitude and latitude.
_cheb_sph2cart(lam, lat) = (cos(lat)*cos(lam), cos(lat)*sin(lam), sin(lat))

function _cheb_moire()
    # Centers of the beacons.
    boise = [-116.237651, 43.613739]*pi/180
    oxford = [-1.257778, 51.751944]*pi/180
    xb, yb, zb = _cheb_sph2cart(boise...)
    xo, yo, zo = _cheb_sph2cart(oxford...)
    # Make each wave vanish at the antipodal point.
    omega = besselroots(0, 30)[end]/2
    function fa(x, y, z, omega)
        rb = @. msqrt((x-xb)^2+(y-yb)^2+(z-zb)^2)
        ro = @. msqrt((x-xo)^2+(y-yo)^2+(z-zo)^2)
        return 2 .+ besselj.(0, omega*rb) .+ 2 .+ besselj.(0, omega*ro)
    end
    return fa, omega
end

function _cheb_geopeaks(x, y, z)
    return @. 8*(1-x)^2*mexp(-4*(x-0.059)^2 - 2*(y+0.337)^2 - 2*(z+0.940)^2) -
        30*(z/10-mpower(x, 3)-mpower(y, 5))*mexp(-3*(x-0.250)^2 - 2*(y-0.433)^2 - 3*(z-0.866)^2) +
        (20*y-8*mpower(z, 3))*mexp(-2*(x+0.696)^2 - 3*(y+0.123)^2 - 2*(z-0.707)^2) +
        (7*y-10*x+10*mpower(z, 3))*mexp(-3*(x-0.296)^2 - 3*(y+0.814)^2 - 3*(z+0.5)^2)
end
