# Ports of the static methods chebfun.interp1, chebfun.spline, chebfun.pchip
# and chebfun.lagrange (@chebfun/interp1.m, spline.m, pchip.m, lagrange.m).

# MATLAB data argument as a matrix (a Julia vector is a MATLAB column).
_interp1_mat(y::AbstractVector) = reshape(collect(y), :, 1)
_interp1_mat(y::AbstractMatrix) = Matrix(y)
_interp1_mat(y::Number) = fill(y, 1, 1)

# MATLAB mat2cell(yy, repmat(k, numInts, 1), size(yy, 2)).
_interp1_blocks(yy::AbstractMatrix, k::Int, numInts::Int) =
    [yy[(j-1)*k+1:j*k, :] for j in 1:numInts]

"""
    p = chebfun_interp1(x, y)
    p = chebfun_interp1(x, y, method)
    p = chebfun_interp1(x, y, method, dom)
    p = chebfun_interp1(x, y, dom)

CHEBFUN polynomial interpolant at any distribution of points (port of the
static method `chebfun.interp1`).  With vectors `x` and `y`, returns the
CHEBFUN `p` defined on the domain `[x(1), x(end)]` corresponding to the
polynomial interpolant through the data `y[j]` at the points `x[j]`.

If `y` is a matrix with more than one column then `y[:, j]` is taken as the
value to be matched at `x[j]` and `p` is an array-valued CHEBFUN with each
column corresponding to the appropriate interpolant.  `y` may also be a
CHEBFUN, which is then sampled at `x`.

`method` specifies alternative interpolation methods (`nothing` for the
default):
- "linear": linear interpolation
- "spline": piecewise cubic spline interpolation (SPLINE)
- "pchip": shape-preserving piecewise cubic interpolation
- "cubic": same as "pchip"
- "poly": polynomial interpolation, as described above (default)
- "trig": trigonometric polynomial interpolation
- "periodic": same as "trig"

For the trigonometric case, if the endpoints of the domain coincide with the
first and the last interpolation points, the average of the corresponding
function values is interpolated.

`dom` restricts the result `p` to the domain `dom`.

Example (interpolant in 11 equispaced points of the Runge function):

    ff = x -> 1/(1 + 25x^2)
    x = linspace(-1, 1, 11)
    p = chebfun_interp1(x, ff.(x))

See also `chebfun_spline`, `chebfun_pchip`.
"""
function chebfun_interp1(x, y, method = nothing, dom = nothing)
    # Parse inputs:
    if dom === nothing && method !== nothing && !(method isa Union{AbstractString,Symbol})
        dom = method
        method = nothing
    end
    dom = (dom === nothing || isempty(dom)) ? Float64[] : Float64.(vec(collect(dom)))

    if method === nothing || (method isa AbstractArray && isempty(method))
        # Default to poly:
        method = "poly"
    end
    method = String(method)

    # Ensure x and y are both column vectors:
    x = vec(collect(x))
    if !(y isa AbstractChebfun)
        y = _interp1_mat(y)
        if size(y, 1) == 1
            y = permutedims(y)
        end
    end

    # Sort x and also y if y is not a chebfun:
    idx = msortperm(x)
    x = x[idx]
    if y isa AbstractChebfun
        y = _interp1_mat(feval(y, x))
    else
        y = y[idx, :]
    end

    # Set default domain if none was supplied.
    if isempty(dom)
        dom = [x[1], x[end]]
    end

    if method == "poly"
        p = _interp1_interp1Poly(x, y, dom)
    elseif method in ("trig", "periodic")
        p = _interp1_interp1Trig(x, y, dom)
    elseif method == "spline"
        p = chebfun_spline(x, y, dom)
    elseif method in ("pchip", "cubic")
        p = chebfun_pchip(x, y, dom)
    elseif method == "linear"
        p = _interp1_interp1Linear(x, y, dom)
    else
        cheb_error("CHEBFUN:CHEBFUN:interp1:method", "Unknown method '$method'")
    end
    return p
end

# Polynomial interpolation
function _interp1_interp1Poly(x, y, dom)
    # Compute barycentric weights for these points:
    w = baryWeights(x)
    # Define the interpolant using CHEBTECH.BARY():
    f = VecOp(z -> bary(z, y, x, w))
    # Construct a CHEBFUN:
    p = chebfun(f, dom, length(x))
    return p
end

# Trigonometric interpolation
function _interp1_interp1Trig(x, y, dom)
    # Remove a periodic end-point and interpolate the average:
    if norm([x[1], x[end]] .- dom) / (dom[end] - dom[1]) < 100 * eps()
        x = x[1:end-1]
        y = copy(y)
        y[1, :] = (y[1, :] .+ y[end, :]) ./ 2
        y = y[1:end-1, :]
    end

    n = length(x)
    # Evaluate the interpolant on n equally spaced points using
    # the trigonometric barycentric formula:
    xx = trigpts(n, dom)
    fx = trigBary(xx, y, x, dom)
    # Construct a CHEBFUN:
    p = chebfun(fx, dom, "trig")
    return p
end

# Linear interpolation
function _interp1_interp1Linear(x, y, dom)
    # Include breaks defined in the domain
    breaks = munique([vec(dom); vec(x)])

    # Number of intervals:
    numInts = length(breaks) - 1

    # Piecewise Chebyshev grid:
    xx = chebpts(fill(2, numInts), breaks, 2)

    # Evaluate on the Chebyshev grid using built-in INTERP1:
    yy = _minterp1linear(x, y, xx)

    # Construct the CHEBFUN:
    data = _interp1_blocks(yy, 2, numInts)
    p = chebfun(data, breaks, "chebkind", 2)

    # Restrict if needed:
    if (dom[1] > x[1]) || (dom[end] < x[end])
        p = restrict(p, dom)
    end
    return p
end

"""
    f = chebfun_spline(x, y)
    f = chebfun_spline(x, y, d)

CHEBFUN cubic spline data interpolation (port of the static method
`chebfun.spline`).  Returns a CHEBFUN `f` with domain `[x(1), x(end)]`
representing the cubic spline interpolant to the data values `y` at the data
sites `x`.  If `y` is a vector, then `y[j]` is the value to be matched at
`x[j]`; if `y` is a matrix, then `y[:, j]` (or `y[j, :]`, whichever fits) is
taken as the value to be matched at `x[j]`.  With `d`, `f` is defined on the
domain `d`.

Ordinarily, the not-a-knot end conditions are used.  However, if `y` contains
two more values than `x` has entries, then the first and last value in `y`
are used as the end slopes for the cubic spline.

Example:

    x = collect(0.0:10); y = sin.(x)
    f = chebfun_spline(x, y)

See also `chebfun_interp1`, `chebfun_pchip`.
"""
function chebfun_spline(x, y, d = nothing)
    x = vec(collect(x))
    if d === nothing
        d = x[[1, end]]
    end
    d = Float64.(vec(collect(d)))

    # Include breaks defined in the domain
    breaks = munique([d; x])

    # Number of intervals:
    numInts = length(breaks) - 1

    # Piecewise Chebyshev grid:
    xx = chebpts(fill(4, numInts), breaks, 2)

    # Forgive some transpose issues:
    y = _interp1_mat(y)
    if !(size(y, 2) in (length(x), length(x) + 2))
        y = permutedims(y)
    end

    # Evaluate on the Chebyshev grid using built-in SPLINE:
    yy = _mspline(x, y, xx)
    if size(yy, 1) == 1
        # (MATLAB returns a column for scalar-valued data.)
        yy = permutedims(yy)
    end

    # Orientate nicely:
    if !any(size(yy, 1) .== 4 .* (length(x) .+ (-1:1)))
        yy = permutedims(yy)
    end

    # Construct the CHEBFUN:
    data = _interp1_blocks(yy, 4, numInts)
    f = chebfun(data, breaks, "chebkind", 2)

    # Restrict if needed:
    if (d[1] > x[1]) || (d[end] < x[end])
        f = restrict(f, d)
    end
    return f
end

"""
    f = chebfun_pchip(x, y)
    f = chebfun_pchip(x, y, d)

CHEBFUN cubic Hermite interpolating polynomial (port of the static method
`chebfun.pchip`).  Returns a CHEBFUN `f` representing a certain
shape-preserving piecewise cubic Hermite interpolant to the values `y` at the
sites `x`.  If `y` is a vector, then `y[j]` is the value to be matched at
`x[j]`; if `y` is a matrix, then `y[:, j]` is taken as the value to be matched
at `x[j]`.  With `d`, `f` is defined on the domain `d`.

Example:

    x = collect(-3.0:3); y = [-1, -1, -1, 0, 1, 1, 1]
    f = chebfun_pchip(x, y)

See also `chebfun_spline`, `chebfun_interp1`.
"""
function chebfun_pchip(x, y, d = nothing)
    # Ensure x is a column vector:
    x = vec(collect(x))
    if d === nothing
        d = x[[1, end]]
    end
    d = Float64.(vec(collect(d)))

    # Include breaks defined in the domain
    breaks = munique([d; x])

    # Number of intervals:
    numInts = length(breaks) - 1

    # Piecewise Chebyshev grid:
    xx = chebpts(fill(4, numInts), breaks, 2)

    # Forgive some transpose issues:
    y = _interp1_mat(y)
    if !any((size(y, 1) == length(x), size(y, 2) == 1))
        y = permutedims(y)
    end

    # Evaluate on the Chebyshev grid using built-in PCHIP:
    if size(y, 2) == 1   # Note, PCHIP does weird things with orientation!
        yy = permutedims(_mpchip(x, vec(y), xx))
    else
        yy = permutedims(_mpchip(x, permutedims(y), xx))
    end

    # Construct the CHEBFUN:
    data = _interp1_blocks(yy, 4, numInts)
    f = chebfun(data, breaks, "chebkind", 2)

    # Restrict if needed:
    if (d[1] > x[1]) || (d[end] < x[end])
        f = restrict(f, d)
    end
    return f
end

"""
    f = chebfun_lagrange(x)
    f = chebfun_lagrange(x, dom)

Compute Lagrange basis functions (port of the static method
`chebfun.lagrange`): a CHEBFUN `f` representing the Lagrange polynomials for
the points `x[1], ..., x[n]`.  That is, each column of `f` is a polynomial of
degree n-1 which satisfies `f(x) = I`.  `dom` restricts the result to the
domain `dom`; it _must_ be passed if `x` is a scalar.

See also `chebfun_interp1`, `vander`.
"""
function chebfun_lagrange(x, varargin...)
    x = x isa Number ? [x] : vec(collect(x))
    # Check inputs:
    n = length(x)
    if n == 0
        return chebfun()
    elseif n == 1 && isempty(varargin)
        cheb_error("CHEBFUN:CHEBFUN:lagrange:nodomain",
                   "Domain must be specified when X is a scalar.")
    end

    # Check for uniqueness:
    if length(munique(x)) != n
        cheb_error("CHEBFUN:CHEBFUN:lagrange:nonunique",
                   "Interpolation points must be unique.")
    end

    # Make interpolation data (identity matrix):
    y = eye(n)

    # X values must be sorted for INTERP1:
    idx = msortperm(x)
    x = x[idx]
    y = y[:, idx]

    # Call INTERP1():
    f = chebfun_interp1(x, y, "poly", varargin...)
    return f
end
