# Port of @chebfun/inv.m (inverse FUNCTION of a monotone chebfun).

"""
    finv = inv(f)
    finv = inv(f, pref)
    finv = inv(f, [pref,] "algorithm", algstr, "eps", tol, "splitting", "on",
               "monocheck", "on", "rangecheck", "on")

Invert a CHEBFUN (port of @chebfun/inv.m): attempts to compute the inverse of
the monotonic CHEBFUN `f`.

* `"algorithm", ALGSTR` selects the algorithm used to compute the values of
  the inverse of `f`:
  - "roots": compute the inverse using `roots()`.
  - "newton": compute the inverse using a Newton iteration.
  - "bisection": use bisection as the rootfinder.
  - "regulafalsi": use Regula Falsi as the rootfinder.
  - "illinois": use Illinois as the rootfinder.
  - "brent": use Brent's method as the rootfinder (the default).
* `pref` (a ChebfunPref) gives the preferences used when constructing the
  inverse.
* `"eps", TOL` constructs with relative tolerance `TOL` (default `eps()`).
* `"splitting", "on"` enables breakpoint detection locally for INV.  This is
  particularly advisable if `f` has zero derivatives at its endpoints.
* `"monocheck", "on"` enables an optional check for monotonicity.
* `"rangecheck", "on"` enforces that the range of `finv` exactly matches the
  domain of `f` (by adding a linear function).

Example:

    x = chebfun(x -> x)
    f = x + .5*abs(x) + .6*sign(x - .5)
    g = inv(f)

See also `roots`.
"""
function inv(f::ChebFun, varargin...)
    # No quasimatrix support:
    if numColumns(f) > 1
        cheb_error("CHEBFUN:CHEBFUN:inv:noquasi",
                   "INV does not support array-valued CHEBFUN objects or quasimatrices.")
    end

    # Parse the inputs:
    tol, opts, pref = _inv_parseInputs(f, varargin...)

    if opts.monoCheck
        # Compute the derivative:
        fp = diff(f)
        # Monotonicity check:
        _inv_doMonoCheck(f, fp, tol, pref.splitting)
    else
        fp = nothing
    end

    # Find the domain of the output:
    gEnds = vec(_linalg_mat(minandmax(f)[1]))
    fBreaks = f.domain[2:end-1]
    gBreaksL = _inv_vec(_inv_feval(f, fBreaks, "left"))   # We must evaluate to the left and the
    gBreaksR = _inv_vec(_inv_feval(f, fBreaks, "right"))  # of breaks in f in case there are jumps.
    gBreaks = chebfun_tolUnion(gBreaksL, gBreaksR)
    gDomain = chebfun_tolUnion(gEnds, gBreaks)

    # Compute the inverse:
    if opts.algorithm == 1      # Algorithm based on ROOTS.
        g = chebfun(VecOp(x -> _inv_fInverseRoots(f, x, tol)), gDomain, pref, "noVectorCheck")
    elseif opts.algorithm == 2  # Newton iteration algorithm.
        g = chebfun(VecOp(x -> _inv_fInverseNewton(f, fp, x, tol)), gDomain, pref, "noVectorCheck")
    elseif opts.algorithm == 3  # Bisection based algorithm.
        g = chebfun(VecOp(x -> _inv_fInverseBisection(f, x)), gDomain, pref, "noVectorCheck")
    elseif opts.algorithm == 4  # Regula Falsi based algorithm.
        g = chebfun(VecOp(x -> _inv_fInverseRegulaFalsi(f, x)), gDomain, pref, "noVectorCheck")
    elseif opts.algorithm == 5  # Illinois based algorithm.
        g = chebfun(VecOp(x -> _inv_fInverseIllinois(f, x)), gDomain, pref, "noVectorCheck")
    elseif opts.algorithm == 6  # Brent's method.
        g = chebfun(VecOp(x -> _inv_fInverseBrent(f, x)), gDomain, pref, "noVectorCheck")
    else
        cheb_error("CHEBFUN:CHEBFUN:inv:algorithm", "Invalid algorithm selected.")
    end

    # Scale so that the range of g is the domain of f:
    if opts.rangeCheck
        g = _inv_adjustRange(g, f.domain)
    end

    return g
end

_inv_feval(f, x, args...) = narrowreal(feval(f, x, args...))

_inv_vec(x::Number) = [x]
_inv_vec(x::AbstractArray) = vec(x)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Input parsing.

function _inv_parseInputs(f, varargin...)
    # Default options:
    tol = eps()
    opts = MStruct(monoCheck = false, rangeCheck = false,
                   algorithm = 6)   # Default  = brent's method.
    args = collect(Any, varargin)

    # Parse preference input:
    if !isempty(args) && args[1] isa ChebfunPref
        pref = chebfunpref(args[1])
        popfirst!(args)
    else
        pref = chebfunpref()
    end

    # Parse name/value pairs.
    while length(args) > 1
        name = lowercase(String(args[1]))
        if name == "splitting"
            pref.splitting = _inv_checkOnOff(args[2])
        elseif name == "eps"
            tol = args[2]
        elseif name == "monocheck"
            opts.monoCheck = _inv_checkOnOff(args[2])
        elseif name == "rangecheck"
            opts.rangeCheck = _inv_checkOnOff(args[2])
        elseif name == "algorithm"
            alg = lowercase(String(args[2]))
            if alg == "roots"
                opts.algorithm = 1
            elseif alg == "newton"
                opts.algorithm = 2
            elseif alg == "bisection"
                opts.algorithm = 3
            elseif alg == "regulafalsi"
                opts.algorithm = 4
            elseif alg == "illinois"
                opts.algorithm = 5
            elseif alg == "brent"
                opts.algorithm = 6
            else
                cheb_error("CHEBFUN:CHEBFUN:inv:badAlgo",
                           "Unrecognized value for 'algorithm' input.")
            end
        else
            cheb_error("CHEBFUN:CHEBFUN:inv:inputs",
                       "$(args[1]) is an unrecognised input to INV().")
        end
        popfirst!(args)
        popfirst!(args)
    end

    # Assign preferences:
    if opts.algorithm == 2
        # TODO:  CHEBFUN is not supposed to set the refinementFunction
        # preference because it doesn't belong to the list of "abstract"
        # preferences required of all techs.  Do we really need to alter it
        # here?
        pref.techPrefs.refinementFunction = "resampling"
    end
    pref.techPrefs.chebfuneps = tol
    pref.techPrefs.minSamples = length(f)
    pref.techPrefs.sampleTest = false

    return tol, opts, pref
end

# Convert 'on' and 'off' strings to their logical equivalents.
function _inv_checkOnOff(value)
    if value isa Union{AbstractString,Symbol}
        v = lowercase(String(value))
        if v == "on"
            return true
        elseif v == "off"
            return false
        end
        return value
    end
    return value != 0
end

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Monotonicity and range checks.

function _inv_doMonoCheck(f, fp, tol, splitYesNo)
    tPoints = _inv_vec(roots(fp))
    if !isempty(tPoints)
        endtest = zeros(length(tPoints))
        for k in 1:length(tPoints)
            endtest[k] = minimum(abs.(tPoints[k] .- f.domain))
        end
        if any(endtest .> 100 .* abs.(_inv_vec(_inv_feval(f, tPoints))) .* tol)
            cheb_error("CHEBFUN:CHEBFUN:inv:doMonoCheck:notMonotonic",
                       "F must be monotonic on its domain.")
        elseif !splitYesNo
            cheb_warn("CHEBFUN:CHEBFUN:inv:doMonoCheck:singularEndpoints",
                      "F is monotonic, but its inverse has singular endpoints. " *
                      "Enabling breakpoint detection is advised.")
        end
    end
    return nothing
end

function _inv_adjustRange(g, fDomain)
    x = chebfun(VecOp(x -> x), g.domain)
    gRange, gx = minandmax(g)
    gRange = vec(_linalg_mat(gRange))
    gx = vec(_linalg_mat(gx))
    dgx = gx[2] - gx[1]
    g = plus(plus(g, rdivide(mtimes(minus(gx[2], x), fDomain[1] - gRange[1]), dgx)),
             rdivide(mtimes(minus(x, gx[1]), fDomain[end] - gRange[2]), dgx))
    return g
end

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Inverse finding algorithms.  (Each takes a column of points x and returns
# the column of values of the inverse.)

# Compute F^{-1}(X) using CHEBFUN.ROOTS().
function _inv_fInverseRoots(f, x, tol)
    x = vec(x)
    y = zeros(length(x))
    # Vectorise:
    for j in 1:length(x)
        temp = _inv_vec(roots(minus(f, x[j])))
        if length(temp) != 1
            fvals = _inv_vec(_inv_feval(f, f.domain))
            err = abs.(fvals .- x[j])
            k = mfindmin(err)[2]
            if err[k] > 100 * tol * abs(fvals[k])
                cheb_error("CHEBFUN:CHEBFUN:inv:notmonotonic2", "f must be monotonic.")
            end
            temp = temp[k:k]
        end
        y[j] = temp[1]
    end
    return y
end

# Compute F^{-1}(X) using a Newton iteration.
function _inv_fInverseNewton(f, fp, x, tol)
    x = vec(x)
    tol = tol / 5
    y = zeros(length(x))

    # compute the derivative of f:
    if fp === nothing
        fp = diff(f)
    end

    # If the sample points are dense enough in the construction domain that
    # our initial guesses scheme for the Newton iteration will work (see
    # below), use that.  Otherwise, compute the inverse with ROOTS.
    if length(x) >= length(f)
        t = f.domain[1]
        for j in 1:length(x)
            # Do Newton iteration with solution for previous sample point as
            # the starting guess:
            ft = _inv_feval(f, t) - x[j]
            counter = 0
            while abs(ft) > tol
                fpt = _inv_feval(fp, t)
                t = t - ft / fpt
                ft = _inv_feval(f, t) - x[j]
                counter = counter + 1
                if counter > 10
                    # TODO:  Issue a warning here?
                    break
                end
            end
            y[j] = t
        end
    else
        y = _inv_fInverseRoots(f, x, tol)
    end
    return y
end

# Compute F^{-1}(X) using Bisection.
function _inv_fInverseBisection(f, x)
    x = vec(x)
    a = f.domain[1]
    b = f.domain[end]
    c = (a + b) / 2

    # The loop below is written for functions which are monotone increasing.
    # Flip the signs if this is not the case.
    fab = _inv_vec(_inv_feval(f, [a, b]))
    sgn = sign(fab[2] - fab[1])

    while norm(b .- a, Inf) >= eps()
        vals = sgn .* (_inv_feval(f, c) .- x)
        # Bisection:
        I1 = (vals .<= -eps())
        I2 = (vals .>= eps())
        I3 = .!I1 .& .!I2
        a = I1 .* c .+ I2 .* a .+ I3 .* c
        b = I1 .* b .+ I2 .* c .+ I3 .* c
        c = (a .+ b) ./ 2
    end
    y = c
    return y isa Number ? fill(y, length(x)) : y
end

# Compute F^{-1}(X) using Regula Falsi.
function _inv_fInverseRegulaFalsi(f, x)
    x = vec(x)
    a = f.domain[1]
    b = f.domain[end]
    fa = _inv_feval(f, a) .- x
    fb = _inv_feval(f, b) .- x
    c = b .- fb .* (b - a) ./ (fb .- fa)  # Regula Falsi
    cOld = Inf

    while norm(c .- cOld, Inf) >= eps()
        cOld = c
        fc = _inv_feval(f, c) .- x

        I1 = (fc .< 0)
        I2 = (fc .> 0)
        I3 = .!I1 .& .!I2
        a = I1 .* c .+ I2 .* a .+ I3 .* c
        b = I1 .* b .+ I2 .* c .+ I3 .* c
        fa = I1 .* fc .+ I2 .* fa .+ I3 .* fc
        fb = I1 .* fb .+ I2 .* fc .+ I3 .* fc
        step = -fb .* (b .- a) ./ (fb .- fa)
        step[isnan.(step)] .= 0
        c = b .+ step
    end
    y = c
    return y
end

# Compute F^{-1}(X) using the Illinois algorithm.
function _inv_fInverseIllinois(f, x)
    x = vec(x)
    a = f.domain[1]
    b = f.domain[end]
    fa = _inv_feval(f, a) .- x
    fb = _inv_feval(f, b) .- x
    c = b .- fb .* (b - a) ./ (fb .- fa)  # Regula Falsi
    cOld = Inf

    side = zeros(size(x))

    while norm(c .- cOld, Inf) >= eps()
        cOld = c
        fc = _inv_feval(f, c) .- x

        I1 = (fc .< 0)
        I2 = (fc .> 0)
        I3 = .!I1 .& .!I2
        a = I1 .* c .+ I2 .* a .+ I3 .* c
        b = I1 .* b .+ I2 .* c .+ I3 .* c
        fa = I1 .* fc .+ I2 .* fa .+ I3 .* fc
        fb = I1 .* fb .+ I2 .* fc .+ I3 .* fc

        # (As in MATLAB, the logical masks side(I1) == -1 etc. have length
        # nnz(I1) and so index the first nnz(I1) entries.)
        idx = findall(side[I1] .== -1)
        fb[idx] = fb[idx] ./ 2
        side[I1] .= -1
        idx = findall(side[I1] .== 1)
        fa[idx] = fa[idx] ./ 2
        side[I2] .= 1

        step = -fb .* (b .- a) ./ (fb .- fa)
        step[isnan.(step)] .= 0
        c = b .+ step
    end
    y = c
    return y
end

# Compute F^{-1}(X) using Brent's method.
#
# References:
# [1] en.wikipedia.org/w/index.php?title=Brent%27s_method&oldid=610174347
# [2] Brent, R. P. (1973), "Chapter 4: An Algorithm with Guaranteed
#     Convergence for Finding a Zero of a Function", Algorithms for
#     Minimization without Derivatives, Englewood Cliffs, NJ: Prentice-Hall.
function _inv_fInverseBrent(f, x)
    x = vec(x)
    # Set a and b:
    a = f.domain[1]
    b = f.domain[end]

    # Calculate f(a) and f(b) (including x shift):
    fa = _inv_feval(f, a) .- x
    fb = _inv_feval(f, b) .- x
    fs = Inf

    # Make a and b vectors:
    z = zeros(size(x))
    a = a .+ z
    b = b .+ z

    # if |f(a)| < |f(b)| then swap (a,b) end if:
    idx = abs.(fa) .< abs.(fb)

    tmp = a[idx]
    a[idx] = b[idx]
    b[idx] = tmp

    tmp = fa[idx]
    fa[idx] = fb[idx]
    fb[idx] = tmp

    # Set c = a;
    c = copy(a)
    fc = copy(fa)

    # Set mFlag and delta:
    mFlag = trues(size(x))   # <-- Stores previous decision state.
    delta = eps()

    # Initialise these too:
    s = copy(a)
    d = copy(c)

    while (norm(fs, Inf) > eps()) && (norm(b .- a, Inf) > eps() * norm([b; a], Inf))
        # Inverse quadratic:
        s_iq = a .* fb .* fc ./ ((fa .- fb) .* (fa .- fc)) .+ b .* fa .* fc ./ ((fb .- fa) .* (fb .- fc)) .+
               c .* fa .* fb ./ ((fc .- fa) .* (fc .- fb))
        # Secant:
        s_sc = b .- fb .* (b .- a) ./ (fb .- fa)
        # Bisection:
        s_bi = (a .+ b) ./ 2

        # Decide which update to use.  Essentially the same as described on
        # the Wikipedia page given above (permalink).

        # if f(a) ~= f(c) and f(b) ~= f(c) then (vectorized)
        idx = (fa .!= fc) .& (fb .!= fc)
        s = copy(s)
        s[idx] = s_iq[idx]    # Take the inverse quadratic step.
        s[.!idx] = s_sc[.!idx] # Take the secant step.

        # Conditions for bisection:
        q = (3 .* a .+ b) ./ 4
        idx = ((q .< b) .& ((s .< q) .| (s .> b))) .|           # condition 1a
              ((b .<= q) .& ((s .< b) .| (s .> q))) .|          # condition 1b
              (mFlag .& (abs.(s .- b) .>= abs.(b .- c) ./ 2)) .| # condition 2
              (.!mFlag .& (abs.(s .- b) .>= abs.(c .- d) ./ 2)) .| # condition 3
              (mFlag .& (abs.(b .- c) .< delta)) .|             # condition 4
              (.!mFlag .& (abs.(c .- d) .< delta)) .|           # condition 5
              (abs.(b .- a) .< delta)
        s[idx] = s_bi[idx]   # Take the bisection step.
        mFlag = idx          # <-- Stores previous decision state.

        # Calculate f(s) (including x shift):
        fs = _inv_vec(_inv_feval(f, s)) .- x

        # Store as previous values for next iteration:
        d = c
        c = copy(b)
        fc = copy(fb)

        # if f(a) f(s) < 0 then b := s else a := s end if (vectorized)
        idx = fa .* fs .<= 0
        b[idx] = s[idx]
        fb[idx] = fs[idx]
        a[.!idx] = s[.!idx]
        fa[.!idx] = fs[.!idx]

        # if |f(a)| < |f(b)| then swap (a,b) end if: (vectorized)
        idx = abs.(fa) .< abs.(fb)
        tmp = a[idx]
        a[idx] = b[idx]
        b[idx] = tmp
        tmp = fa[idx]
        fa[idx] = fb[idx]
        fb[idx] = tmp
    end

    # Output y:
    y = s
    return y
end
