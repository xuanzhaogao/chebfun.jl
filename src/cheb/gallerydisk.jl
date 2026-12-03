# Port of the numerical branches of +cheb/gallerydisk.m.

const _CHEB_GALLERYDISK_NAMES = (
    "challenge", "flower", "poisson", "ellipsepeg", "roundpeg", "squarepeg",
    "tiltedpeg", "wave", "yinyang",
)

"""
    f = cheb.gallerydisk([name])
    f, fa = cheb.gallerydisk([name]; nargout=2)

Return a DiskFun example. With `nargout=2`, also return its construction
function or, for the Poisson example, the constructed DiskFun. The
`ellipsepeg`, `flower`, `roundpeg`, and `yinyang` handles take polar
arguments `(t, r)`. The other handles take Cartesian `(x, y)`.

Available names are `challenge` (SIAM 100-digit challenge), `ellipsepeg`,
`flower`, `poisson`, `roundpeg`, `translatepeg`, `squarepeg`, `tiltedpeg`,
`wave`, and `yinyang`. Omit `name` to choose a gallery entry at random.
"""
function gallerydisk(name::Union{AbstractString,Symbol} = rand(_CHEB_GALLERYDISK_NAMES);
                     nargout::Int = 1)
    name = lowercase(String(name))
    if name == "challenge"
        fa = (x, y) -> @. mexp(sin(50*x/3)) + sin(60*mexp(y/3)) + sin(70*sin(x/3)) +
                       sin(sin(80*y/3)) - sin(10*((x+y)/3)) + (x^2+y^2)/(4*3^2)
        f = diskfun(fa)
    elseif name == "ellipsepeg"
        fa = (t, r) -> @. 1/(1+mpower(4*((r*cos(t))^2+0.5*(r*sin(t))^2), 20))
        f = diskfun(fa, "polar")
    elseif name == "flower"
        fa = (t, r) -> @. sin(21*pi*(1+cos(pi*r))*(r^2-2*mpower(r, 5)*cos(5*(t-0.11))))
        f = diskfun(fa, "polar")
    elseif name == "poisson"
        rhs = (t, r) -> -mexp(-40*mpower(r^2-1, 4)) *
                         msinh(5*(1-mpower(r, 11)*cos(11*(t-1/msqrt(2)))))
        bc = t -> 0*t+1
        f = diskfun_poisson(rhs, bc, 512)
        fa = f
    elseif name == "roundpeg"
        fa = (t, r) -> @. 1/(1+mpower(2*r, 100))
        f = diskfun(fa, "polar")
    elseif name == "translatepeg"
        fa = (x, y) -> @. 1/(1+2*mpower((x-0.2)^2+x^2, 20))
        f = diskfun(fa)
    elseif name == "squarepeg"
        fa = (x, y) -> @. 1/((1+mpower(2*x, 20))*(1+mpower(2*y, 20)))
        f = diskfun(fa)
    elseif name == "tiltedpeg"
        fa = (x, y) -> @. 1/((1+mpower(2*x+0.4*y, 20))*(1+mpower(2*y-0.4*x, 20)))
        f = diskfun(fa)
    elseif name == "wave"
        fa = (x, y) -> @. cos(20*x+5*y)^2*(1-(x^2+y^2))
        f = diskfun(fa)
    elseif name == "yinyang"
        fa = (t, r) -> @. -cos((sin(pi*r)*cos(t) + sin(2*pi*r)*sin(t))/4)
        f = diskfun(fa, "polar")
    else
        cheb_error("CHEB:GALLERYDISK:unknown:unknownFunction", "Unknown function.")
    end
    return nargout > 1 ? (f, fa) : f
end
