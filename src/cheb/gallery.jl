# Port of the numerical branches of +cheb/gallery.m.

const _CHEB_GALLERY_NAMES = (
    "airy", "bessel", "blasius", "bump", "chirp", "daubechies", "erf",
    "fishfillet", "gamma", "gaussian", "jitter", "kahaner", "motto",
    "random", "rose", "runge", "seismograph", "Si", "sinefun1", "sinefun2",
    "spikycomb", "stegosaurus", "vandercheb", "vandermonde", "wiggly", "wild",
    "zigzag",
)

"""
    f = cheb.gallery([name])
    f, fa = cheb.gallery([name]; nargout=2)

Return a ChebFun or quasimatrix example. Omit `name` to choose one at random.
The second output is the construction function or, for examples produced by
ChebFun operations, a function that evaluates the resulting object.

Available names are `airy` (Airy Ai), `bessel` (J₀), `blasius` (Blasius
ODE), `bump` (smooth compact support), `chirp` (increasing frequency),
`daubechies` (wavelet scaling function), `erf`, `fishfillet` (wild
oscillations), `gamma` (with poles), `gaussian` (on the real line),
`jitter` (piecewise constant), `kahaner` (four spikes), `motto` (Chebfun
motto), `random` (random interpolant), `rose` (complex sinusoid), `runge`,
`seismograph` (tanh and growing oscillation), `Si` (sine integral),
`sinefun1`, `sinefun2`, `spikycomb` (25 peaks), `stegosaurus` (maximum of
wiggly and x/10), `vandercheb`, `vandermonde`, `wiggly`, `wild` (iterated
function), and `zigzag` (a polynomial that looks piecewise linear).
"""
function gallery(name::Union{AbstractString,Symbol} = rand(_CHEB_GALLERY_NAMES);
                 nargout::Int = 1)
    name = lowercase(String(name))
    if name == "airy"
        fa = x -> airyai.(x)
        f = chebfun(fa, [-40, 40])
    elseif name == "bessel"
        fa = x -> @. besselj(0, x)
        f = chebfun(fa, [-100, 100])
    elseif name == "blasius"
        op = u -> 2*diff(u, 3) + u.*diff(u, 2)
        bc = (x, u) -> [u(0); diff(u)(0); diff(u)(10)-1]
        N = Chebfun.chebop(op, [0, 10], bc)
        N.init = chebfun([3.55542, 4.25907, 0.43669, -0.21367,
                        0.06382, -0.00118, -0.00865, 0.00306], [0, 10], "coeffs")
        # Compile the nonlinear solve when the Blasius example is selected.
        f = Base.inferencebarrier(\)(N, 0)
        fa = x -> f(x)
    elseif name == "bump"
        fa = x -> @. Float64(abs(x) < 1)*mexp(-1/(1-x^2))
        f = chebfun(fa, [-2, 2])
    elseif name == "chirp"
        fa = x -> @. sin(x*mexp(x))
        f = chebfun(fa, [0, 5])
    elseif name == "daubechies"
        f = Base.inferencebarrier(_cheb_daubechies)(10)
        fa = x -> f(x)
    elseif name == "erf"
        fa = x -> merf.(x)
        f = chebfun(fa, [-10, 10])
    elseif name == "fishfillet"
        fa = x -> @. cos(x)*sin(mexp(x))
        f = chebfun(fa, [0, 6])
    elseif name == "gamma"
        fa = x -> mgamma.(x)
        f = chebfun(fa, [-4, 4], "blowup", "on", "splitting", "on")
    elseif name == "gaussian"
        fa = x -> @. mexp(-x^2/2)/msqrt(2*pi)
        f = chebfun(fa, [-Inf, Inf])
    elseif name == "jitter"
        fa = x -> @. mround(mexp(x)*2*sin(8*x))
        f = chebfun(fa, "splitting", "on")
    elseif name == "kahaner"
        fa = x -> @. inv(mcosh(10*(x-0.2)))^2 + mpower(inv(mcosh(100*(x-0.4))), 4) +
                  mpower(inv(mcosh(1000*(x-0.6))), 6) + mpower(inv(mcosh(1000*(x-0.8))), 8)
        f = chebfun(fa, [0, 1])
    elseif name == "motto"
        motto = Base.inferencebarrier(Chebfun.scribble)("there is no fun like chebfun")
        f = exp(3im*motto)
        fa = x -> f(x)
    elseif name == "random"
        f = chebfun(rand(100))
        fa = x -> f(x)
    elseif name == "rose"
        m = 5
        n = 4
        fa = t -> @. cos(m/n*t)*cos(t) + im*cos(m/n*t)*sin(t)
        f = chebfun(fa, [0, 8*pi], "trig")
    elseif name == "runge"
        fa = x -> @. 1/(1 + x^2)
        f = chebfun(fa, [-5, 5])
    elseif name == "seismograph"
        fa = x -> @. mtanh(20*sin(12*x)) + 0.02*mexp(3*x)*sin(300*x)
        f = chebfun(fa)
    elseif name == "si"
        f = cumsum(chebfun(x -> sin(x)/x, [-50, 50]))
        fa = x -> f(x)
    elseif name == "sinefun1"
        fa = x -> 1.75 .+ sin.(50 .* x)
        f = chebfun(fa)
    elseif name == "sinefun2"
        fa = x -> @. mpower(1.75 + sin(50*x), 1.0001)
        f = chebfun(fa)
    elseif name == "spikycomb"
        fa = x -> @. mexp(x)*mpower(inv(mcosh(4*sin(40*x))), mexp(x))
        f = chebfun(fa)
    elseif name == "stegosaurus"
        fa = x -> begin
            a = @. sin(x) + sin(x^2)
            b = x ./ 10
            _cheb_gallery_max.(narrowreal(a), narrowreal(b))
        end
        f = chebfun(fa, [0, 10], "splitting", "on")
    elseif name == "vandercheb"
        f = chebpoly(0:5)
        f = simplify(cheb2quasi(f))
        fa = x -> f(x)
    elseif name == "vandermonde"
        fa = x -> mpower(x, rowmat(0:5))
        f = chebfun(fa, "vectorize")
        f = simplify(cheb2quasi(f))
    elseif name == "wiggly"
        fa = x -> @. sin(x) + sin(x^2)
        f = chebfun(fa, [0, 10])
    elseif name == "wild"
        fa = _cheb_wild
        f = chebfun(fa, [-1, 1])
    elseif name == "zigzag"
        f = cumsum(chebfun(t -> sign(sin(100*t/(2-t))), 10000))
        fa = x -> f(x)
    else
        cheb_error("CHEB:GALLERY:unknown:unknownFunction", "Unknown function.")
    end
    return nargout > 1 ? (f, fa) : f
end

# MATLAB max compares magnitudes, then phase angles, if either input is complex.
_cheb_gallery_max(a::Real, b::Real) = mmax(a, b)
_cheb_gallery_max(a::Number, b::Number) =
    isnan(b) ? a : (isnan(a) || _mgt(b, a) ? b : a)

# nth-order approximation to the Daubechies scaling function phi_2.
function _cheb_daubechies(n)
    _, phi = _cheb_daub(n)
    return chebfun([phi; 0], [0, 3], "equi")
end

function _cheb_daub(n)
    s = msqrt(3)
    if n == 0
        x = collect(0:2)
        phi = [0, (1+s)/2, (1-s)/2]
    else
        c = [1+s, 3+s, 3-s, 1-s] ./ 4
        x2, phi2 = _cheb_daub(n-1)
        pp = [phi2; 0*phi2]
        N = 2^(n-1)
        ii = collect(1:6*N)
        phi = c[1]*pp[ii]
        for k in 2:4
            ii = ii[[(5*N+1):6*N; 1:5*N]]
            phi = phi + c[k]*pp[ii]
        end
        x = [x2; x2 .+ 3] ./ 2
    end
    return x, phi
end

# "Wild" from Trefethen, Computing Numerically with Functions (2007).
function _cheb_wild(x)
    f = @. sin(pi*x)
    s = f
    for j in 1:15
        # The literal fourth power reproduces the MATLAB length with FFTW 3.3.8.
        f = @. (3/4)*(1 - 2*f^4)
        s = s .+ f
    end
    return s
end
