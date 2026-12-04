# Ports of the top-level randnfun.m and smoothie.m.

"""
    f = randnfun(lambda)
    f = randnfun(lambda, dom)
    f = randnfun(lambda, n)
    f = randnfun(lambda, "big")   (or "norm")
    f = randnfun(lambda, "trig")
    f = randnfun(lambda, "complex")
    f = randnfun()

Smooth random function (port of randnfun.m).  Returns a CHEBFUN on [-1,1]
with maximum frequency <= 2pi/lambda and standard normal distribution N(0,1)
at each point.  `f` can be regarded as a sample path of a Gaussian process.
It is obtained by calling `randnfun(lambda, "trig")` on an interval 20%
longer and restricting the result to [-1,1].

* `randnfun(lambda, dom)` returns a result with domain `dom = [a, b]`.
* `randnfun(lambda, n)` returns a quasimatrix (array-valued CHEBFUN) with
  `n` independent columns.
* `randnfun(lambda, "big")` normalizes the output by dividing it by
  `sqrt(lambda/2)`, so white noise is approached in the limit lambda -> 0,
  with an indefinite integral corresponding to standard Brownian motion.
* `randnfun(lambda, "trig")` returns a random periodic function, defined by a
  finite Fourier-Wiener series with independent normally distributed
  coefficients of equal variance.
* `randnfun(lambda, "complex")` returns a complex random function.  The
  variance is the same as in the real case (i.e., not twice as great).
* `randnfun()` uses the default value lambda = 1.  Combinations such as
  `randnfun(dom)` and `randnfun("big", lambda)` are allowed so long as `n`, if
  present, is preceded by an explicit specification of lambda.

(Julia's random number streams differ from MATLAB's, so the functions differ
from MATLAB's for the same seed; their statistics are the same.)

Reference: S. Filip, A. Javeed, and L. N. Trefethen, "Smooth random
functions, random ODEs, and Gaussian processes," SIAM Review, 61 (2019), pp.
185-205.

See also `smoothie`.
"""
function randnfun(varargin...)
    lambda, n, dom, makebig, trig, cmplx = _randnfun_parseInputs(varargin...)

    if trig    # periodic case: finite Fourier-Wiener series.
               # See sec. 16.3 of Kahane, "Some Random Series of Functions".
               # Usually Fourier-Wiener series are written with sines and
               # cosines, but we use complex arithmetic because that's what
               # the trigtech constructor expects with 'coeffs'.
               # The reordered index vector ii is introduced so that the
               # random coefficients are chosen in the order corresponding to
               # wave numbers 0, 1, -1, 2, -2, 3, ....
        L = dom[end] - dom[1]
        m = Int(floor(L / lambda))
        c = randn(2 * n, 2 * m + 1)                     # real numbers, var 1
        ii = [collect(2*m+1:-2:1); collect(2:2:2*m)]
        c = permutedims(c[:, ii])
        c = (c[:, 1:n] .+ im .* c[:, n .+ (1:n)]) ./ sqrt(2)   # complex coeffs, var 1
        if !cmplx
            c = (c .+ flipud(conj.(c))) ./ sqrt(2)      # real coeffs, var 1
        end
        if makebig
            c = c ./ sqrt(L)   # on [-1,1], coeffs from N(0,1/2) (finite F-W series)
        else
            c = c ./ sqrt(2 * m + 1) # regardless of domain, function values from N(0,1)
        end
        f = chebfun(c, dom, "trig", "coeffs")

    else       # nonperiodic case: call periodic case and restrict

        dx = max(0.2, 2 * lambda / (dom[end] - dom[1]))
        dom2 = dom[1] .+ [0, (1 + dx) * (dom[end] - dom[1])]
        m = mround((dom[end] - dom[1]) / lambda)

        if lambda == Inf
            c = randn()
            if cmplx
                c = (c + im * randn()) / sqrt(2)
            end
            if makebig
                c = c / sqrt(dom2[end] - dom2[1])
            end
            f = chebfun(c, dom)        # random constant function
            return f
        end

        if cmplx
            if makebig
                f = randnfun(lambda, n, dom2, "big", "trig", "complex")
            else
                f = randnfun(lambda, n, dom2, "trig", "complex")
            end
        else
            if makebig
                f = randnfun(lambda, n, dom2, "big", "trig")
            else
                f = randnfun(lambda, n, dom2, "trig")
            end
        end

        # restrict the result to the prescribed interval
        x = chebpts(Int(5 * m + 20), dom)  # this number is large enough...
        f = chebfun(feval(f, x), dom)      # ...so this is equiv. to f{dom(1),dom(2)}
        f = simplify(f, 1e-13)             # loosened tolerance gives clean Cheb series

    end
    return f
end

function _randnfun_parseInputs(varargin...)
    lambda = NaN
    n = NaN
    dom = NaN
    makebig = false
    trig = false
    cmplx = false

    for v in varargin
        if v isa Union{AbstractString,Symbol}
            s = String(v)
            if s[1] == 'n' || s[1] == 'b'
                makebig = true
            elseif s[1] == 't'
                trig = true
            elseif s[1] == 'c'
                cmplx = true
            else
                cheb_error("CHEBFUN:randnfun", "Unrecognized string input")
            end
        elseif !(v isa Number) && length(v) != 1
            dom = Float64.(vec(collect(v)))
        elseif lambda isa Number && isnan(lambda)
            lambda = float(_linalg_scalar(v))
        else
            n = Int(_linalg_scalar(v))
        end
    end

    if lambda isa Number && isnan(lambda)
        lambda = 1.0      # default space scale
    end
    if n isa Number && isnan(n)
        n = 1             # default number of columns
    end
    if dom isa Number && isnan(dom)
        dom = [-1.0, 1.0] # default domain
    end
    return lambda, n, dom, makebig, trig, cmplx
end

"""
    f = smoothie()
    f = smoothie(dom)
    f = smoothie(n)
    f = smoothie("trig")
    f = smoothie("complex")

Random function C-infinity but nowhere analytic (port of smoothie.m).
Returns a CHEBFUN on [-1,1] corresponding to a function that is C-infinity
but not analytic.  The function is derived from a Fourier series with random
coefficients of root-exponentially decreasing amplitudes.  `f` is obtained by
calling `smoothie("trig")` on an interval 20% longer and restricting the
result to [-1,1].

* `smoothie(dom)` returns a result with domain `dom = [a, b]`.
* `smoothie(n)` returns a quasimatrix (array-valued CHEBFUN) with `n`
  independent columns.
* `smoothie("trig")` returns a periodic smoothie.
* `smoothie("complex")` returns a complex smoothie.

See also `randnfun`.
"""
function smoothie(varargin...)
    n, dom, trig, cmplx = _smoothie_parseInputs(varargin...)
    L = dom[end] - dom[1]
    m = Int(mround(ceil(2000 * L))) + 1

    if cmplx   # complex case: call real case twice
        if trig
            f = rdivide(plus(smoothie(n, dom, "trig"), mtimes(1.0im, smoothie(n, dom, "trig"))), sqrt(2))
        else
            f = rdivide(plus(smoothie(n, dom), mtimes(1.0im, smoothie(n, dom))), sqrt(2))
        end
        return f
    end

    if !trig   # nonperiodic case: call periodic case and restrict
        dom2 = dom[1] .+ [0, 1.2 * (dom[end] - dom[1])]
        f = smoothie(n, dom2, "trig")
        x = chebpts(Int(mround(2.5 * m)) + 20, dom)  # this number is large enough...
        f = chebfun(feval(f, x), dom)                # ...so this matches f{dom(1),dom(2)}
        f = simplify(f)
        return f
    end

    c = randn(m, n) .+ im .* randn(m, n)          # random coeffs
    c[1, :] = sqrt(2) .* real.(c[1, :])
    c = (exp.(-sqrt.(collect(1:m) ./ L)) .* c) ./ sqrt(L)  # root-exponential decay
    c = [conj.(c[end:-1:2, :]); c]                # symmetrize for real result

    if cmplx
        cheb_error("CHEBFUN:smoothie:UnknownOption", "Unknown input parameter.")
    end

    f = chebfun(c, dom, "trig", "coeffs")
    return f
end

function _smoothie_parseInputs(varargin...)
    n = NaN
    dom = NaN
    trig = false
    cmplx = false

    for v in varargin
        if v isa Union{AbstractString,Symbol}
            s = String(v)
            if s[1] == 't'
                trig = true
            elseif s[1] == 'c'
                cmplx = true
            else
                cheb_error("CHEBFUN:smoothie", "Unrecognized string input")
            end
        elseif !(v isa Number) && length(v) != 1
            dom = Float64.(vec(collect(v)))
        else
            n = Int(_linalg_scalar(v))
        end
    end

    if n isa Number && isnan(n)
        n = 1             # default number of columns
    end
    if dom isa Number && isnan(dom)
        dom = [-1.0, 1.0] # default domain
    end
    return n, dom, trig, cmplx
end
