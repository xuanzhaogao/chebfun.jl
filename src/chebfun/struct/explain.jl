# Top-level explain.m.

"""
    out = explain(ff)
    out = explain(ff, epsval)

Port of chebfun/explain.m: shows exactly how Chebfun chops a Chebyshev series
(the "plotcoeffs plot for experts" of Aurentz and Trefethen, "Chopping a
Chebyshev series", ACM Trans. Math. Softw. 43 (2017)).  `ff` is a function
(MATLAB: a string, which Julia does not support) and `epsval` the Chebfun
tolerance (default `chebfuneps()`).

MATLAB draws the plot; here the plot data are returned in an MStruct with
fields

* `f`, `g`: the chopped and unchopped CHEBFUNs on the final grid sampled,
* `gc`, `fc`: absolute values of their Chebyshev coefficients (black dots,
  red circles),
* `plateauPoint`: plateauPoint in [AT] notation (blue square at
  `(plateauPoint - 1, gc[plateauPoint])`),
* `envelope`: the upper envelope of `gc` (green line),
* `j2`, `ruler`: the tilted ruler (magenta line over `0:j2-1`),
* `epsval`.
"""
function explain(ff, epsval = nothing)
    # Set epsval and construct chebfun f:
    if epsval === nothing
        epsval = chebfuneps()
    end
    f, g, pp, j2 = _explain_basicChebfun(ff, epsval)
    nf = length(f)
    ng = length(g)
    # warning if not converged
    if nf == ng
        cheb_error("CHEBFUN:EXPLAIN:Constructor failed to converge.",
                   "Constructor failed to converge.")
    end
    # get Chebyshev coeffs of f and g
    gc = abs.(vec(collect(chebcoeffs(g))))
    fc = abs.(vec(collect(chebcoeffs(f))))
    # create envelope from gc as in Step 1 of standardChop algorithm
    m = gc[end] .* ones(ng)
    for j in ng-1:-1:1
        m[j] = max(gc[j], m[j+1])
    end
    # (MATLAB also replaces zeros of the envelope by the lower axis limit of
    # the plot, which depends on MATLAB's automatic axis scaling.)
    # Ruler from Step 3 of the standardChop algorithm
    tilt = (1 / 3) * log10(epsval) / (j2 - 1)
    ruler = mpower(10.0, tilt .* collect(0:j2-1))
    ruler = ruler .* m[nf+1] ./ ruler[nf+1]
    return MStruct(f = f, g = g, gc = gc, fc = fc, plateauPoint = pp, envelope = m,
                   j2 = j2, ruler = ruler, epsval = epsval)
end

# BASICCHEBFUN   Simplified CHEBFUN constructor.
function _explain_basicChebfun(ff, tol)
    local f, g, plateauPoint, j2
    # loop through powers of 2
    for ii in 4:16
        # current length
        m = 2^ii + 1
        # compute coeffs
        cfs = vec(vals2coeffs(ChebTech2, evalop(ff, chebpts(m))))
        # call local modified version of standardChop
        cutoff, plateauPoint, j2 = _explain_standardChop(cfs, tol)
        # construct f and g
        f = chebfun(cfs[1:cutoff], "coeffs")
        g = chebfun(cfs, "coeffs")
        # check convergence
        if cutoff < m
            return f, g, plateauPoint, j2
        end
    end
    return f, g, plateauPoint, j2
end

# STANDARDCHOP  Modified version of standardChop (also returns plateauPoint
# and j2).
function _explain_standardChop(coeffs, tol = nothing)
    # initialize PLATEAUPOINT and J2
    plateauPoint = length(coeffs)
    j2 = length(coeffs)
    # Set default if fewer than 2 inputs are supplied:
    if tol === nothing
        tol = chebfunpref().chebfuneps
    end
    # Check magnitude of TOL:
    if tol >= 1
        return 1, plateauPoint, j2
    end
    # Make sure COEFFS has length at least 17:
    n = length(coeffs)
    cutoff = n
    if n < 17
        return cutoff, plateauPoint, j2
    end
    # Step 1: Convert COEFFS to a new monotonically nonincreasing
    #         vector ENVELOPE normalized to begin with the value 1.
    b = abs.(coeffs)
    m = b[end] .* ones(n)
    for j in n-1:-1:1
        m[j] = max(b[j], m[j+1])
    end
    if m[1] == 0
        return 1, plateauPoint, j2
    end
    envelope = m ./ m[1]
    # Step 2: Scan ENVELOPE for a value PLATEAUPOINT, the first point J-1, if
    # any, that is followed by a plateau.
    for j in 2:n
        j2 = mround(Int, 1.25 * j + 5)
        if j2 > n
            # there is no plateau: exit
            return cutoff, plateauPoint, j2
        end
        e1 = envelope[j]
        e2 = envelope[j2]
        r = 3 * (1 - mlog(e1) / mlog(tol))
        plateau = (e1 == 0) | (e2 / e1 > r)
        if plateau
            # a plateau has been found: go to Step 3
            plateauPoint = j - 1
            break
        end
    end
    # Step 3: fix CUTOFF at a point where ENVELOPE, plus a linear function
    # included to bias the result towards the left end, is minimal.
    if envelope[plateauPoint] == 0
        cutoff = plateauPoint
    else
        j3 = sum(envelope .>= mpower(tol, 7 / 6))
        if j3 < j2
            j2 = j3 + 1
            envelope[j2] = mpower(tol, 7 / 6)
        end
        cc = log10.(envelope[1:j2])
        cc = cc .+ linspace(0, (-1 / 3) * log10(tol), j2)
        d = mfindmin(cc)[2]
        cutoff = max(d - 1, 1)
    end
    return cutoff, plateauPoint, j2
end
