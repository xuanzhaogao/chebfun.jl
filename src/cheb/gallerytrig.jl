# Port of the numerical branches of +cheb/gallerytrig.m.

const _CHEB_GALLERYTRIG_NAMES = (
    "AMsignal", "FMsignal", "gibbs", "gibbsinterp", "noisyfun", "random",
    "sinefun1", "sinefun2", "starburst", "tsunami", "wavepacket", "weierstrass",
)

"""
    f = cheb.gallerytrig([name])
    f, fa = cheb.gallerytrig([name]; nargout=2)

Return a periodic ChebFun example. Omit `name` to choose one at random.
The second output is the construction function or an evaluator of `f`.

Available names are `AMsignal` (amplitude modulation), `FMsignal` (frequency
modulation), `gibbs` (Gibbs–Wilbraham approximation of a square wave),
`gibbsinterp` (square wave interpolant), `noisyfun` (smooth signal with
noise), `random` (random interpolant), `sinefun1`, `sinefun2`, `starburst`
(complex example), `tsunami` (periodic ODE), `wavepacket` (Gaussian-modulated
cosine), and `weierstrass` (first eight terms of the fractal).
"""
function gallerytrig(name::Union{AbstractString,Symbol} = rand(_CHEB_GALLERYTRIG_NAMES);
                     nargout::Int = 1)
    name = lowercase(String(name))
    if name == "amsignal"
        fa = x -> @. cos(50*x)*(1+0.2*cos(5*x))
        f = chebfun(fa, [-pi, pi], "trig")
    elseif name == "fmsignal"
        fa = x -> @. cos(50*x+4*sin(5*x))
        f = chebfun(fa, [-pi, pi], "trig")
    elseif name == "gibbs"
        n = 20
        N = collect(1:2:n)
        terms = x -> @. (4/pi)*sin(N*x)/N
        fa = x -> _cheb_gallerytrig_series(terms, x)
        f = chebfun(fa, [-pi, pi], "trig")
    elseif name == "gibbsinterp"
        n = 20
        fa = x -> @. 2*(real(x) > 0) - 1
        f = chebfun(fa, [-pi, pi], "trig", 2*n+1)
    elseif name == "noisyfun"
        n = 200
        xx = trigpts(n, [-pi, pi])
        ff = mexp(sin.(xx)) + 0.05*randn(n)
        f = chebfun(ff, [-pi, pi], "trig")
        fa = x -> f(x)
    elseif name == "random"
        f = chebfun(rand(100), [-pi, pi], "trig")
        fa = x -> f(x)
    elseif name == "sinefun1"
        fa = x -> @. 1.75 + sin(16*pi*x)
        f = chebfun(fa, "trig")
    elseif name == "sinefun2"
        fa = x -> @. mpower(1.75 + sin(16*pi*x), 1.0001)
        f = chebfun(fa, "trig")
    elseif name == "starburst"
        fa = t -> @. (3 + sin(10*t) + sin(61*mexp(0.8*sin(t)+0.7)))*mexp(im*t)
        f = chebfun(fa, [-pi, pi], "trig")
    elseif name == "tsunami"
        op = (x, u) -> diff(u, 2) + diff(u) + 600*(1+sin(x)).*u
        L = Chebfun.chebop(op, [-pi, pi], "periodic")
        f = L \ 1
        fa = x -> f(x)
    elseif name == "wavepacket"
        fa = x -> @. mexp(-5*x^2)*cos(50*x)
        f = chebfun(fa, [-pi, pi], "trig")
    elseif name == "weierstrass"
        k = 8
        K = collect(1:k)
        terms = x -> @. mpower(2, -K)*cos(mpower(4, K)*x)
        fa = x -> _cheb_gallerytrig_series(terms, x)
        f = chebfun(fa, [-pi/4, pi/4], "trig")
    else
        cheb_error("CHEB:GALLERYTRIG:unknown:unknownFunction", "Unknown function.")
    end
    return nargout > 1 ? (f, fa) : f
end

_cheb_gallerytrig_series(terms, x::Number) = msum(terms(x))

function _cheb_gallerytrig_series(terms, x::AbstractArray)
    # MATLAB multiplies harmonics by x(:)' and sums down the harmonic dimension.
    # Its weights have length(x) columns, so x must be a row or a column.
    if !isempty(x) && length(x) != maximum(size(x))
        throw(DimensionMismatch("Expected a row or column of points."))
    end
    y = permutedims(msum(terms(rowmat(vec(x))), 1))
    return x isa AbstractVector ? vec(y) : y
end
