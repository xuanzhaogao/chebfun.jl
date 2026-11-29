# Port of the top-level lebesgue.m.

"""
    L = lebesgue(x)
    L = lebesgue(x, a, b)          /   lebesgue(x, [a, b])
    L = lebesgue(..., "trig")
    L, Lconst = lebesgue(...; nargout = 2)

Port of lebesgue.m: Lebesgue function for a set of interpolation points.

`lebesgue(X)`, where `X` is a set of points in [-1, 1], returns the Lebesgue
function associated with polynomial interpolation in those points.

`lebesgue(X, a, b)` or `lebesgue(X, [a, b])`, where `X` is a set of points in
[a, b], returns the Lebesgue function associated with polynomial
interpolation in those points in that domain.

`lebesgue(..., "trig")` does the same but for trigonometric interpolation
instead of polynomial interpolation.

`L, LCONST = lebesgue(...; nargout = 2)` also returns the Lebesgue constant
(`norm(L, Inf)`, computed only when asked for, as MATLAB's `nargout == 2`).

Example: compare the Lebesgue functions and constants for 8 Chebyshev,
Legendre, and equispaced points in [-1, 1]:

    n = 8
    L, c = lebesgue(chebpts(n); nargout = 2)
    L, c = lebesgue(legpts(n); nargout = 2)
    L, c = lebesgue(linspace(-1, 1, n); nargout = 2)
"""
function lebesgue(x, varargin...; nargout::Int = 1)
    # Parse inputs.
    d, doTrig = _lebesgue_parseInputs(x, varargin...)

    # Construct the appropriate Lebesgue function.
    if doTrig
        L = _lebesgue_trigLebesgue(x, d)
    else
        L = _lebesgue_polyLebesgue(x, d)
    end

    # Return the Lebesgue constant if asked.
    if nargout == 2
        Lconst = norm(L, Inf)
        return L, Lconst
    end

    return L
end

_lebesgue_isnumeric(a) = a isa Number || a isa AbstractArray{<:Number}
_lebesgue_istrig(a) = (a isa AbstractString || a isa Symbol) && lowercase(String(a)) == "trig"

function _lebesgue_parseInputs(x, varargin...)
    # Parse inputs.  (NB:  We've already stripped out the X input.)
    nargin = 1 + length(varargin)
    if nargin == 1          # LEBESGUE(X)
        d = [-1.0 1.0]
        doTrig = false
    elseif nargin == 2      # LEBESGUE(X, [A B]) or LEBESGUE(X, 'trig')
        if _lebesgue_isnumeric(varargin[1])
            d = varargin[1]
            doTrig = false
        elseif _lebesgue_istrig(varargin[1])
            d = [-1.0 1.0]
            doTrig = true
        else
            cheb_error("CHEBFUN:lebesgue:parseInputs:badArg1", "Invalid argument.")
        end
    elseif nargin == 3      # LEBESGUE(X, A, B) or LEBESGUE(X, [A B], 'trig')
        if _lebesgue_isnumeric(varargin[1]) && _lebesgue_isnumeric(varargin[2])
            d = [varargin[1] varargin[2]]
            doTrig = false
        elseif _lebesgue_isnumeric(varargin[1]) && _lebesgue_istrig(varargin[2])
            d = varargin[1]
            doTrig = true
        else
            cheb_error("CHEBFUN:lebesgue:parseInputs:badArg2", "Invalid argument.")
        end
    elseif nargin == 4      # LEBESGUE(X, A, B, 'trig')
        if _lebesgue_isnumeric(varargin[1]) && _lebesgue_isnumeric(varargin[2]) &&
           _lebesgue_istrig(varargin[3])
            d = [varargin[1] varargin[2]]
            doTrig = true
        else
            cheb_error("CHEBFUN:lebesgue:parseInputs:badArg3", "Invalid argument.")
        end
    else
        cheb_error("CHEBFUN:lebesgue:parseInputs:tooManyArgs",
                   "Too many input arguments.")
    end

    # (A Julia Vector [a, b] is MATLAB's row vector [a b].)
    isrow2 = (d isa AbstractVector && length(d) == 2) ||
             (d isa AbstractMatrix && size(d) == (1, 2))
    if !isrow2 || (d[1] >= d[2])
        cheb_error("CHEBFUN:lebesgue:parseInputs:badDom",
                   "Domain input must be either two numbers or a row vector with " *
                   "two elements, listed in ascending order.")
    end
    d = floatvec(d)

    if any(xi -> xi < d[1] - 10 * eps(d[1]), x) || any(xi -> xi > d[2] + 10 * eps(d[2]), x)
        cheb_error("CHEBFUN:lebesgue:parseInputs:pointsOutsideDomain",
                   @sprintf("Interpolation points must be inside domain ([%.6f %.6f]).",
                            d[1], d[2]))
    end

    return d, doTrig
end

# POLYLEBESGUE   Compute Lebesgue function for polynomial interpolation.
#   X - Interpolation nodes.
#   D - Interpolation domain.
function _lebesgue_polyLebesgue(x, d)
    xv = floatvec(x)

    # Compute the barycentric weights for the interpolation grid.
    w = baryWeights(xv)

    # Set preferences.
    pref = chebfunpref()
    pref.techPrefs.sampleTest = false
    if pref.tech <: ChebTech
        # In between the interpolation nodes, the Lebesgue function is
        # guaranteed by definition to be a polynomial of degree at most
        # length(x) - 1.
        pref.techPrefs.fixedLength = length(xv)
    end

    # Set breakpoints at the interpolation nodes.  (NB:  unique() returns the
    # points in sorted order.)
    dom = munique([xv; d])
    L = chebfun(VecOp(t -> _lebesgue_polyLebesgueFun(t, xv, w)), dom, pref)

    if pref.tech <: ChebTech
        # Since we fixed the degree for chebtech-based representations, we must
        # call simplify manually.
        L = simplify(L)
    end

    return L
end

# POLYLEBESGUEFUN:  Evaluate Lebesgue function for poly. interp. grid at a point.
#   T - Evaluation points.
#   X - Interpolation nodes.
#   W - Barycentric weights.
function _lebesgue_polyLebesgueFun(t, x, w)
    # Based on barycentric formula.
    L = ones(size(t))      # Note: L(x) = 1
    mem = ismember(t, x)
    for i in eachindex(t)
        if !mem[i]
            xx = w ./ (t[i] .- x)
            L[i] = sum(abs.(xx)) / abs(sum(xx))
        end
    end
    return L
end

# TRIGLEBESGUE   Compute Lebesgue function for trigonometric interpolation.
#   X - Interpolation nodes (odd-length vector).
#   D - Interpolation domain.
function _lebesgue_trigLebesgue(x, d)
    # NB:  This code only works if the number of points is odd.
    xv = floatvec(x)

    # Map from the domain in d to [-pi, pi].
    map = t -> (pi / (d[2] - d[1])) .* (2 .* t .- d[1] .- d[2])

    # Map the points to [-pi, pi], since trigBaryWeights() assumes the points
    # come from there.
    xm = map(xv)

    # Remove a periodic endpoint.  This will make it so that, e.g.,
    # lebesgue(linspace(-pi, pi, 16), 'trig') does the "expected" thing instead
    # of treating -pi and pi as two distinct points that are really, really
    # close to each other.
    if norm([xm[1], xm[end]] .- [-pi, pi], Inf) < 2 * pi * eps()
        xm = xm[1:end-1]
    end

    # We can't deal with even-length grids.
    if mod(length(xm), 2) == 0
        cheb_error("CHEBFUN:lebesgue:trigLebesgue:evenLengthGrid",
                   "LEBESGUE for trigonometric interpolation requires an " *
                   "odd-length grid.\n(If you supplied an odd-length grid, " *
                   "perhaps it has a periodic endpoint?)")
    end

    # Evaluate the barycentric weights.
    w = trigBaryWeights(xm)

    # Set breakpoints at the interpolation nodes.
    dom = munique([xv; d])
    L = chebfun(VecOp(t -> _lebesgue_trigLebesgueFun(map(t), xm, w)), dom)

    return L
end

# TRIGLEBESGUEFUN:  Evaluate Lebesgue func. for trig. interp. grid at a point.
#   T - Evaluation points.
#   X - Interpolation nodes (odd-length vector).
#   W - Trigonometric barycentric weights.
function _lebesgue_trigLebesgueFun(t, x, w)
    # NB:  This code only works if the number of points is odd.

    # Based on the trigonometric barycentric formula.
    L = ones(size(t))      # Note: L(x) = 1
    mem = ismember(t, x)
    for i in eachindex(t)
        if !mem[i]
            xx = w ./ sin.((t[i] .- x) ./ 2)
            L[i] = sum(abs.(xx)) / abs(sum(xx))
        end
    end
    return L
end

export lebesgue
