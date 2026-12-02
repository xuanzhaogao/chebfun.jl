# Port of the numerical branches of +cheb/gallery3.m.

const _CHEB_GALLERY3_NAMES = (
    "aurentz", "barth10", "bessel", "cassini", "clebsch", "doublehelix", "genz1",
    "genz2", "genz3", "genz4", "griewank", "hoop", "kummer", "lattice", "levy",
    "octant", "rastrigin", "rosenbrock", "runge", "shubert", "toyfunction", "wagon",
)

"""
    f = cheb.gallery3([name])
    f, fa = cheb.gallery3([name]; nargout=2)

Return a ChebFun3 example, usually on `[-1,1]^3`, and optionally its
construction function. Omit `name` to choose one at random. Available names
are `aurentz` (travelling radial bump), `barth10`, `bessel`, `cassini`,
`clebsch`, `doublehelix`, `genz1` (oscillatory), `genz2` (corner peak),
`genz3` (Gaussian peak), `genz4` (product peak), `griewank`, `hoop`,
`kummer`, `lattice`, `levy`, `octant`, `rastrigin`, `rosenbrock`, `runge`,
`shubert`, `toyfunction` (different modal ranks), and `wagon` (3D SIAM
100-digit challenge function).
"""
function gallery3(name::Union{AbstractString,Symbol} = rand(_CHEB_GALLERY3_NAMES);
                  nargout::Int = 1)
    name = lowercase(String(name))
    if name == "aurentz"
        r = 0.6
        fa = (x, y, t) -> @. mexp(-((x-r*cos(pi*t))^2 + (y-r*sin(pi*t))^2)/0.1)
        f = chebfun3(fa)
    elseif name == "barth10"
        a = 1
        p = (msqrt(5) + 1) / 2
        p4 = mpower(p, 4)
        fa = (x, y, z) -> @. 8*(x^2 - p4*y^2) * (y^2 - p4*z^2) *
            (z^2 - p4*x^2) * (mpower(x, 4) + mpower(y, 4) + mpower(z, 4) -
            2*x^2*y^2 - 2*x^2*z^2 - 2*y^2*z^2) +
            a*(3 + 5*p)*(x^2+y^2+z^2-a)^2*(x^2+y^2+z^2-(2-p)*a)^2
        f = chebfun3(fa)
    elseif name == "bessel"
        fa = (x, y, z) -> @. besselj(0, 10*msqrt(x^2+y^2+z^2))
        f = chebfun3(fa)
    elseif name == "cassini"
        a = 0.4
        fa = (x, y, z) -> @. ((x-a)^2 + y^2)*((x+a)^2 + y^2) - mpower(z, 4)
        f = chebfun3(fa)
    elseif name == "clebsch"
        fa = (x, y, z) -> @. 81*(mpower(x, 3) + mpower(y, 3) + mpower(z, 3)) -
            189*(x^2*y + x^2*z + y^2*x + y^2*z + z^2*x + z^2*y) + 54*(x*y*z) +
            126*(x*y + x*z + y*z) - 9*(x^2+y^2+z^2) - 9*(x+y+z) + 1
        f = chebfun3(fa)
    elseif name == "doublehelix"
        fa = (x, y, z) -> @. abs(((x+im*y)*mexp(im*z))^2-1)^2
        f = chebfun3(fa, [-1.5, 1.5, -1.5, 1.5, -6, 6])
    elseif name == "genz1"
        fa = (x, y, z) -> @. cos(pi + 5*(x+y+z))
        f = chebfun3(fa)
    elseif name == "genz2"
        fa = (x, y, z) -> @. 1/(16 + 5*(x+y+z))
        f = chebfun3(fa)
    elseif name == "genz3"
        fa = (x, y, z) -> @. mexp(-25*(x^2+y^2+z^2))
        f = chebfun3(fa)
    elseif name == "genz4"
        fa = (x, y, z) -> @. 1/((0.04+x^2)*(0.04+y^2)*(0.04+z^2))
        f = chebfun3(fa)
    elseif name == "griewank"
        fa = (x, y, z) -> @. x^2/4000 + y^2/4000 + z^2/4000 -
                          cos(x)*cos(y/msqrt(2))*cos(z/msqrt(3)) + 1
        f = chebfun3(fa, [-50, 50, -50, 50, -50, 50])
    elseif name == "hoop"
        fa = (x, y, z) -> @. z^2 + 0.5*(x^2+y^2-0.5)^2
        f = chebfun3(fa)
    elseif name == "kummer"
        fa = (x, y, z) -> @. mpower(x, 4) + mpower(y, 4) + mpower(z, 4) - 0.1*(x^2+y^2+z^2) -
                          0.5*(x^2*y^2 + x^2*z^2 + y^2*z^2) + 0.1*x*y*z - 1
        f = chebfun3(fa)
    elseif name == "lattice"
        fa = (x, y, z) -> @. cos(2*pi*x)^2 + cos(2*pi*y)^2 + cos(2*pi*z)^2
        f = chebfun3(fa, "trig")
    elseif name == "levy"
        fa = (x, y, z) -> @. sin(pi*(1 + (x-1)/4))^2 + ((z-1)/4)^2*(1+sin(2*pi*(z-1)/4)^2) +
                          ((x-1)/4)^2*(1+10*sin(pi*(1 + (x-1)/4)+1)^2) +
                          ((y-1)/4)^2*(1+10*sin(pi*(1 + (y-1)/4)+1)^2)
        f = chebfun3(fa, [-10, 10, -10, 10, -10, 10])
    elseif name == "octant"
        fa = (x, y, z) -> @. msqrt(x^2+y^2+z^2)
        f = chebfun3(fa, [0, 1, 0, 1, 0, 1])
    elseif name == "rastrigin"
        fa = (x, y, z) -> @. 30 + (x^2-10*cos(2*pi*x)) + (y^2-10*cos(2*pi*y)) + (z^2-10*cos(2*pi*z))
        f = chebfun3(fa)
    elseif name == "rosenbrock"
        fa = (x, y, z) -> @. 100*(y-x^2)^2 + (x-1)^2 + 100*(z-y^2)^2 + (y-1)^2
        f = chebfun3(fa, [-2, 2, -2, 2, -2, 2])
    elseif name == "runge"
        fa = (x, y, z) -> @. 1/(1+x^2+y^2+z^2)
        f = chebfun3(fa)
    elseif name == "shubert"
        fa = (x, y, z) -> @. (cos(2*x+1) + 2*cos(3*x+2) + 3*cos(4*x+3) + 4*cos(5*x+4) + 5*cos(4*x+5)) *
                          (cos(2*y+1) + 2*cos(3*y+2) + 3*cos(4*y+3) + 4*cos(5*y+4) + 5*cos(4*y+5)) *
                          (cos(2*z+1) + 2*cos(3*z+2) + 3*cos(4*z+3) + 4*cos(5*z+4) + 5*cos(4*z+5))
        f = chebfun3(fa)
    elseif name == "toyfunction"
        fa = (x, y, z) -> @. 3*mpower(x, 7)*z + y*z + y*z^2 + mlog(2+y)*mpower(z, 3) - 2*mpower(z, 5)
        f = chebfun3(fa)
    elseif name == "wagon"
        fa = (x, y, z) -> @. mexp(sin(50*x)) + sin(60*mexp(y))*sin(60*z) +
                          sin(70*sin(x))*cos(10*z) + sin(sin(80*y)) -
                          sin(10*(x+z)) + (x^2+y^2+z^2)/4
        f = chebfun3(fa)
    else
        cheb_error("CHEB:GALLERY3:unknown:unknownFunction", "Unknown function.")
    end
    return nargout > 1 ? (f, fa) : f
end
