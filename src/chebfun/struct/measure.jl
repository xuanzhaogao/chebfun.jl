# @chebfun/measure.m.

"""
    measure(f, a, b)
    measure(f, [a, b])

Port of @chebfun/measure.m: the measure of the set `f^-1([a, b])`, i.e., of
the set of points mapped by the real CHEBFUN `f` to values between `a` and
`b`.  (If `f` is not continuous a warning is issued; the result may be
inaccurate.)
"""
function measure(f::ChebFun, a, b = nothing)
    if b === nothing
        d = a
        if length(d) < 2
            cheb_error("CHEBFUN:CHEBFUN:measure:badInput", "Invalid second input argument.")
        end
        a = d[1]
        b = d[2]
    else
        d = [a, b]
    end
    # d must be a 2X1 or 1X2 vector:
    if !(d isa Union{AbstractVector,Tuple} || (d isa AbstractMatrix && minimum(size(d)) <= 1)) ||
       length(d) > 2
        cheb_error("CHEBFUN:CHEBFUN:measure:badInput", "Invalid second input argument.")
    end
    # Function f must be real valued:
    if !isreal(f)
        cheb_error("CHEBFUN:CHEBFUN:measure:complex",
                   "Complex valued functions can not be measured in Chebfun.")
    end
    # If f is not continuous, results may be wrong.
    if !_measure_iscont(f)
        cheb_warn("CHEBFUN:CHEBFUN:measure:discontinuous",
                  "The function is not continuous, results may be inaccurate.")
    end
    # a should not be greater than b:
    if (a > b) || (a == Inf) || (b == -Inf)
        cheb_error("CHEBFUN:CHEBFUN:measure:badInterval", "a should not be greater than b.")
    end
    if (a == -Inf) && (b == Inf)
        # (MATLAB uses the obsolete field f.ends here.)
        return f.domain[end] - f.domain[1]
    end

    # If a = -inf and b is bounded:
    if (a == -Inf) || (a < minimum(f))
        # A continuous function can not hit a:
        ra = Float64[]
    else
        # Compute the points where the function hits a:
        ra = vec(collect(roots(f - a)))
    end
    # If b == inf and a is bounded:
    if (b == Inf) || (b > maximum(f))
        # A continuous function can not hit b:
        rb = Float64[]
    else
        # Compute the points where the function hits b:
        rb = vec(collect(roots(f - b)))
    end

    # Sort and 'typify' these points into a single array.
    r, t = _measure_sortAndMerge(ra, rb)

    # Compute the derivative of f:
    fp = diff(f)

    # Compute the measure:
    meas = 0.0
    for i in 1:length(r)-1
        if t[i] == 'a'
            if t[i+1] == 'b'
                # Function hits a then b
                meas = meas + r[i+1] - r[i]
            else
                # Two consecutive roots hitting a, make sure the function is
                # inside a and b:
                if (feval(fp, r[i]) >= 0) && (feval(fp, r[i+1]) <= 0)
                    meas = meas + r[i+1] - r[i]
                end
            end
        else
            if t[i+1] == 'a'
                # Function hits b then a
                meas = meas + r[i+1] - r[i]
            else
                # Two consecutive roots hitting b, make sure the function is
                # inside a and b:
                if (feval(fp, r[i]) <= 0) && (feval(fp, r[i+1]) >= 0)
                    meas = meas + r[i+1] - r[i]
                end
            end
        end
    end

    # Search for measure at the boundary points.
    ends = [f.domain[1], f.domain[end]]
    fLeft = feval(f, ends[1])
    fRight = feval(f, ends[end])
    if !isempty(r)
        # Check if there is any measure from the left boundary to the first root.
        if (fLeft >= a) && (fLeft <= b)
            if t[1] == 'a'
                # Function hits a, check derivative:
                if feval(fp, r[1]) <= 0
                    meas = meas + r[1] - ends[1]
                end
            else
                # Function hits b, check derivative:
                if feval(fp, r[1]) >= 0
                    meas = meas + r[1] - ends[1]
                end
            end
        end
        # Check if there is any measure from the last root to the right boundary.
        if (fRight >= a) && (fRight <= b)
            if t[end] == 'a'
                # Function hits a, check derivative:
                if feval(fp, r[end]) >= 0
                    meas = meas + ends[end] - r[end]
                end
            else
                # Function hits b, check derivative:
                if feval(fp, r[end]) <= 0
                    meas = meas + ends[end] - r[end]
                end
            end
        end
    else
        # Function does not hit a or b.
        if (fLeft >= a) && (fLeft <= b)
            if (fRight >= a) && (fRight <= b)
                # In this case measure is the length of the whole interval.
                meas = ends[end] - ends[1]
            else
                # This means the function did hit a or b and but not detected.
                cheb_error("CHEBFUN:CHEBFUN:measure:noRoot", "Root not detected")
            end
        end
    end
    return meas
end

# SORTANDMERGE: a single sorted array r obtained from ra and rb, and the
# vector t of the same length with t[i] = 'a' or 'b' indicating where r[i]
# comes from.  It is assumed that ra and rb have no elements in common.
function _measure_sortAndMerge(ra, rb)
    m = 1; n = 1; i = 1
    lenA = length(ra)
    lenB = length(rb)
    r = zeros(lenA + lenB)
    t = fill('\0', lenA + lenB)
    while (m <= lenA) || (n <= lenB)
        # If one of the arrays is exhausted, copy the second one into output:
        if m > lenA
            while n <= lenB
                r[i] = rb[n]
                t[i] = 'b'
                n += 1
                i += 1
            end
            break
        end
        if n > lenB
            while m <= lenA
                r[i] = ra[m]
                t[i] = 'a'
                m += 1
                i += 1
            end
            break
        end
        # None of the arrays is exhausted;
        if ra[m] < rb[n]
            r[i] = ra[m]
            t[i] = 'a'
            i += 1
            m += 1
        else
            r[i] = rb[n]
            t[i] = 'b'
            i += 1
            n += 1
        end
    end
    # Sanity check:
    if length(r) != lenA + lenB
        # Something has gone wrong.
        cheb_error("CHEBFUN:CHEBFUN:measure:sortAndMerge:duplicateRoots",
                   "Roots likely to have duplication.")
    end
    return r, t
end

# ISCONT: true if the CHEBFUN F is continuous on the closed interval defined
# by its domain.
function _measure_iscont(F::AbstractChebfun)
    isc = true
    for f in _quasimatrix_cols(F)
        isc = _measure_contCheck(f)
        isc || return isc
    end
    return isc
end

function _measure_contCheck(f::ChebFun)
    # Delta functions.
    pref = chebfunpref()
    deltaTol = pref.deltaPrefs.deltaTol
    # (MATLAB calls get(f, 'deltas'), which is empty without DELTAFUNs.)
    out = isdelta(f) ? get(f, "deltas") : zeros(0, 0)
    if !isempty(out)
        deltas = out[2:end, :]
        if any(abs.(deltas) .> deltaTol)
            # Function with non-trivial delta functions is never continuous.
            return false
        end
    end
    # Exponents.
    if !isfinite(f)
        # Function with blowup is never continuous.
        return false
    end
    # Smooth CHEBFUN.
    if length(f.funs) == 1
        # Function with a single fun is always continuous.
        return true
    end
    # Function has more than one FUN:
    dom = f.domain
    valTol = 100 * mmaximum(vec(rowmat(vscale(f) * eps())))
    for i in 2:length(dom)-1
        fLeft = feval(f, dom[i], "left")
        fRight = feval(f, dom[i], "right")
        fMiddle = f.pointValues[i, 1]
        if any(abs.([fLeft - fRight, fLeft - fMiddle, fRight - fMiddle]) .> valTol)
            return false
        end
    end
    return true
end
