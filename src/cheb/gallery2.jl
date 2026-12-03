# Port of the numerical branches of +cheb/gallery2.m.

const _CHEB_GALLERY2_NAMES = (
    "airyreal", "airycomplex", "challenge", "bump", "peaks", "rosenbrock",
    "roundpeg", "smokering", "squarepeg", "tiltedpeg", "waffle",
)

"""
    f = cheb.gallery2([name])
    f, fa = cheb.gallery2([name]; nargout=2)

Return a ChebFun2 example and, with `nargout=2`, its construction function.
Omit `name` to choose one at random. Available names are `airyreal` (real
part of Airy Ai), `airycomplex` (complex Airy Ai), `bump` (smooth compact
support), `challenge` (SIAM 100-digit challenge), `peaks`, `rosenbrock`,
`roundpeg`, `smokering`, `squarepeg`, `tiltedpeg`, and `waffle`.
"""
function gallery2(name::Union{AbstractString,Symbol} = rand(_CHEB_GALLERY2_NAMES);
                  nargout::Int = 1)
    name = lowercase(String(name))
    if name == "airyreal"
        fa = z -> @. real(airyai(z))
        f = chebfun2(fa, [-10, 10, 0, 1])
    elseif name == "airycomplex"
        fa = z -> @. airyai(z)
        f = chebfun2(fa, [-10, 10, -5, 5])
    elseif name == "bump"
        fa = (x, y) -> @. Float64(real(x^2+y^2) < 1) *
                       mexp(-(real(x^2+y^2) < 1)/(1-x^2-y^2))
        f = chebfun2(fa, [-1, 1, -1, 1]*2)
    elseif name == "challenge"
        fa = (x, y) -> @. mexp(sin(50*x)) + sin(60*mexp(y)) + sin(70*sin(x)) +
                       sin(sin(80*y)) - sin(10*(x+y)) + (x^2+y^2)/4
        f = chebfun2(fa)
    elseif name == "peaks"
        fa = (x, y) -> @. 3*(1-x)^2*mexp(-x^2 - (y+1)^2) -
                       10*(x/5 - mpower(x, 3) - mpower(y, 5))*mexp(-x^2 - y^2) -
                       (1/3)*mexp(-(x+1)^2 - y^2)
        f = chebfun2(fa, [-3, 3, -3, 3])
    elseif name == "rosenbrock"
        fa = (x, y) -> @. (1-x)^2 + 100*(y-x^2)^2
        f = chebfun2(fa, [-2, 2, -1, 3])
    elseif name == "roundpeg"
        fa = (x, y) -> @. 1/(1+mpower((2*x)^2+(2*y)^2, 10))
        f = chebfun2(fa)
    elseif name == "smokering"
        fa = (x, y) -> @. mexp(-100*(x^2 - x*y + 2*y^2 - 1/2)^2)
        f = chebfun2(fa)
    elseif name == "squarepeg"
        fa = (x, y) -> @. 1/((1+mpower(2*x, 20))*(1+mpower(2*y, 20)))
        f = chebfun2(fa)
    elseif name == "tiltedpeg"
        fa = (x, y) -> @. 1/((1+mpower(2*x+0.4*y, 20))*(1+mpower(2*y-0.4*x, 20)))
        f = chebfun2(fa)
    elseif name == "waffle"
        fa = (x, y) -> @. 1/(1 + 1e3*((x^2-0.25)^2*(y^2-0.25)^2))
        f = chebfun2(fa)
    else
        cheb_error("CHEB:GALLERY2:unknown:unknownFunction", "Unknown function.")
    end
    return nargout > 1 ? (f, fa) : f
end
