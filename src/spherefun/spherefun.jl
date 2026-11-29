# Ports of the basic @spherefun methods: get, feval (spherical and Cartesian
# coordinates), subsref, sample, sampleTest, coefficients (coeffs2,
# coeffs2vals, vals2coeffs, coeffs2spherefun), sphf2cartf, iscolat, the BMC
# structure helpers (projectOntoBMCI, extractPole, partition, combine),
# domainarea, disp/display, and the methods that are not supported for
# SPHEREFUN objects.

# ---------------------------------------------------------------------- get --
"""
    get(f::SphereFun, prop)

GET method for the SPHEREFUN class (port of @spherefun/get.m).  Valid
properties: "domain", "cols", "rows", "pivotValues", "pivotLocations",
"idxPlus", "idxMinus", "nonZeroPoles".
"""
function get(f::SphereFun, propName)
    p = String(propName)
    if p == "domain"
        return f.domain
    elseif p == "cols"
        return f.cols
    elseif p == "rows"
        return f.rows
    elseif p == "pivotValues"
        return f.pivotValues
    elseif p == "pivotLocations"
        return f.pivotLocations
    elseif p == "blockDiag"
        # (MATLAB lists this case, but SPHEREFUN has no such property.)
        cheb_error("MATLAB:noSuchMethodOrField",
                   "Unrecognized method, property, or field 'blockDiag' for class 'spherefun'.")
    elseif p == "idxPlus"
        return f.idxPlus
    elseif p == "idxMinus"
        return f.idxMinus
    elseif p == "nonZeroPoles"
        return f.nonZeroPoles
    else
        cheb_error("CHEBFUN:SPHEREFUN:get:propName", "$p is not a valid SPHEREFUN property.")
    end
end

# ----------------------------------------------------------------- iscolat ---
"""
    iscolat(f)

True if the SPHEREFUN (or the 2-vector latitude domain) uses co-latitude
coordinates, i.e., the theta domain is [0, pi] (port of @spherefun/iscolat.m).
"""
function iscolat(f)
    if f isa SphereFun
        domain = f.domain[3:4]
    elseif _sa_isnumericarg(f) && length(f) == 2
        domain = vec(collect(f))
    else
        cheb_error("SPHEREFUN:iscolat:unknown",
                   "Input argument of type $(typeof(f)) unknown. " *
                   "Input should be a spherefun or a vector with 2 elements, of which the " *
                   "entries are the domain for latitude")
    end
    colat = [0, pi] # Co-latitude (doubled up)
    return all(domain .- colat .== 0)
end

"""
    domainarea(f::SphereFun) = 4*pi

Area of the domain of f, i.e., the surface area of the unit sphere (port of
@spherefun/domainarea.m).
"""
domainarea(f::SphereFun) = 4 * pi

# ------------------------------------------------------------------- feval ---
"""
    feval(f, lambda, theta)      (spherical coordinates)
    feval(f, x, y, z)            (Cartesian coordinates)
    f(lambda, theta), f(x, y, z)

Evaluate a SPHEREFUN (port of @spherefun/feval.m).  In spherical
coordinates lambda is the azimuthal angle and theta the polar angle
(co-latitude).  In Cartesian coordinates the points must lie on the unit
sphere.  With `:` arguments: `f(:, y, z)` (both solutions x = ±sqrt(...),
stacked), ..., `f(:, :, z)` the trigonometric CHEBFUN on the circle of
latitude z (in the azimuthal angle), etc.
"""
function feval(f::SphereFun, x, y, z)
    if _sa_isnumericarg(x) && _sa_isnumericarg(y) && _sa_isnumericarg(z)
        lambda, theta, rad = _spherefun_cart2sph(x, y, z)
        if any(rad .> (1 + 1e-8))
            cheb_error("CHEBFUN:SPHEREFUN:FEVAL:pointsNotOnSphere",
                       "The specified points to evaluate the function do not " *
                       "lie sufficiently close to the surface of the " *
                       "unit sphere.")
        end
        # Check latitude coordinate system to set the elevation angle
        # appropriately.
        if iscolat(f)
            theta = pi / 2 .- theta
        end
        return feval(f, _spherefun_unbox(lambda, x), _spherefun_unbox(theta, x))
    elseif _sa_iscolon(x) && _sa_iscolon(y) && _sa_iscolon(z)
        return f
    elseif _sa_iscolon(x) && _sa_isnumericarg(y) && _sa_isnumericarg(z)
        r = msqrt.(1 .- y .^ 2 .- z .^ 2)
        return _spherefun_vstack(feval(f, r, y, z), feval(f, .-r, y, z))
    elseif _sa_iscolon(y) && _sa_isnumericarg(x) && _sa_isnumericarg(z)
        r = msqrt.(1 .- x .^ 2 .- z .^ 2)
        return _spherefun_vstack(feval(f, x, r, z), feval(f, x, .-r, z))
    elseif _sa_iscolon(z) && _sa_isnumericarg(x) && _sa_isnumericarg(y)
        r = msqrt.(1 .- x .^ 2 .- y .^ 2)
        return _spherefun_vstack(feval(f, x, y, r), feval(f, x, y, .-r))
    elseif _sa_iscolon(x) && _sa_iscolon(y) && _sa_isnumericarg(z)
        rz = msqrt(1 - z^2)
        return chebfun(VecOp(t -> _sa_tocol(feval(f, rz .* cos.(t), rz .* sin.(t), fill(z, size(t))))),
                       [-pi, pi], "trig")
    elseif _sa_iscolon(x) && _sa_iscolon(z) && _sa_isnumericarg(y)
        ry = msqrt(1 - y^2)
        return chebfun(VecOp(t -> _sa_tocol(feval(f, ry .* cos.(t), fill(y, size(t)), ry .* sin.(t)))),
                       [-pi, pi], "trig")
    elseif _sa_iscolon(y) && _sa_iscolon(z) && _sa_isnumericarg(x)
        rx = msqrt(1 - x^2)
        return chebfun(VecOp(t -> _sa_tocol(feval(f, fill(x, size(t)), rx .* cos.(t), rx .* sin.(t)))),
                       [-pi, pi], "trig")
    else
        cheb_error("CHEBFUN:SPHEREFUN:feval:argin", "Unkown input feval($x,$y,$z)")
    end
end

# Scalars stay scalars (cart2sph of numbers).
_spherefun_unbox(v, x) = v
_spherefun_unbox(v::AbstractArray, x::Number) = length(v) == 1 ? v[1] : v

# MATLAB [a; b] of evaluation results (numbers or arrays).
_spherefun_vstack(a::Number, b::Number) = [a, b]
_spherefun_vstack(a, b) = vcat(a, b)

"""
    az, elev, r = _spherefun_cart2sph(x, y, z)

MATLAB's built-in CART2SPH (clean-room, from its documented definition):
azimuth `atan2(y, x)`, elevation `atan2(z, hypot(x, y))`, radius
`hypot(hypot(x, y), z)`.  Scalar or array inputs (implicit expansion).
"""
function _spherefun_cart2sph(x, y, z)
    hypotxy = hypot.(x, y)
    r = hypot.(hypotxy, z)
    elev = atan.(z, hypotxy)
    az = atan.(y, x)
    return az, elev, r
end

"""
    x, y, z = _spherefun_sph2cart(az, elev, r)

MATLAB's built-in SPH2CART (from its documented definition).
"""
function _spherefun_sph2cart(az, elev, r)
    z = r .* sin.(elev)
    rcoselev = r .* cos.(elev)
    x = rcoselev .* cos.(az)
    y = rcoselev .* sin.(az)
    return x, y, z
end

# ----------------------------------------------------------------- subsref ---
"""
    f(lambda, theta), f(x, y, z)

Port of @spherefun/subsref.m: evaluation in spherical coordinates (two
arguments, see the SEPARABLEAPPROX evaluation) or Cartesian coordinates
(three arguments).  One argument is an error.
"""
(f::SphereFun)(x, y, z) = feval(f, x, y, z)
(f::SphereFun)(x) =
    cheb_error("CHEBFUN:SPHEREFUN:subsref:inputs",
               "Can only evaluate spherefuns at (X,Y,Z) or (LAM,TH)")
Base.getindex(f::SphereFun, x, y, z) = f(x, y, z)

# ------------------------------------------------------------------ sample ---
"""
    X = sample(f::SphereFun)
    X = sample(f, m, n)
    C, D, R = sample(f, m, n; nargout = 3)

Values of a SPHEREFUN on a tensor product grid (port of
@spherefun/sample.m): `X` has size n x m, where n is the number of points in
the latitude (theta) direction (including both poles) and m the number of
points in the longitude (lambda) direction ([-pi, pi), equispaced).  By
default m, n are the lengths of the row and column slices.  With three
outputs the low rank form `X = C * D * R.'`.
"""
function sample(f::SphereFun, varargin...; nargout::Int = 1)
    # Empty check.
    isempty(f) && return Float64[]

    if length(varargin) == 0
        m, n = length(f; nargout = 2)
    elseif length(varargin) == 1
        cheb_error("CHEBFUN:SPHEREFUN:sample:inputs", "Dimension not specified.")
    else
        m = varargin[1]
        n = varargin[2]
        if (m <= 0) || (n <= 0)
            cheb_error("CHEBFUN:SPHEREFUN:sample:inputs",
                       "Number of sample points must be positive.")
        end
    end
    m = Int(m)
    n = Int(n)

    # Use CDR decomposition so we can keep it in low rank form:
    cols, d, rows = cdr(f; nargout = 3)

    C = real(_sa_asmat(sample(cols, max(2 * n - 2, 1))))
    C = C[[collect(n:2*n-2); 1], :]  # Remove doubled up points.
    R = real(_sa_asmat(sample(rows, m)))

    if nargout <= 1
        return C * d * transpose(R)
    else
        return C, d, R
    end
end

"""
    pass = sampleTest(f::SphereFun, sampleOP, tol, flag = false)

Test an evaluation of the input OP against a SPHEREFUN at Halton points
(port of @spherefun/sampleTest.m).  If FLAG is true, the op is evaluated
point by point (unvectorized).
"""
function sampleTest(f::SphereFun, @nospecialize(sampleOP::Union{Function,SeparableApprox}), tol, flag = false)
    domain = f.domain
    if !flag
        # Sample at lots of points if the op is vectorized.
        n = 100
        xeval, yeval = _sa_halton(n, domain)
        # Evaluate the op:
        vOp = _sa_fevalop(sampleOP, xeval, yeval)
    else
        # sample on less points if the op is unvectorized.
        n = 20
        xeval, yeval = _sa_halton(n, domain)
        vOp = zeros(n)
        for jj in eachindex(xeval)
            vOp[jj] = real(_sa_evalscalar(sampleOP, xeval[jj], yeval[jj]))
        end
    end
    vOp = real(vOp)
    # Evaluate the SPHEREFUN:
    vFun = feval(f, xeval, yeval)
    # If the evaluation differs from the op evaluation, SAMPLETEST failed:
    return !(maximum(abs.(vec(vOp) .- vec(vFun))) > 100 * tol)
end

# ------------------------------------------------------------ coefficients ---
# The (Fourier) coefficients of a one-piece CHEBFUN (MATLAB f.coeffs).
_spherefun_coeffsof(c::ChebFun) = c.funs[1].onefun.coeffs

"""
    X = coeffs2(f)
    X = coeffs2(f, m)
    X = coeffs2(f, m, n)
    C, D, R = coeffs2(f, ...; nargout = 3)

2D Fourier coefficients of a SPHEREFUN (port of @spherefun/coeffs2.m):
`f(lambda, theta) = sum_{j,k} X[j,k] exp(i*(k*lambda + j*theta))` in the
doubled-up coordinates, with the matrix in low rank form `X = C * D * R.'`
when three outputs are requested.  With `m` (and `n`), the coefficients are
aliased to m (rows) by n (columns) wave numbers.
"""
function coeffs2(f::SphereFun, varargin...; nargout::Int = 1)
    # Empty check:
    if isempty(f)
        return nothing
    end

    C, D, R = cdr(f; nargout = 3)

    if length(varargin) == 0
        U = _spherefun_coeffsof(C)
        R = _spherefun_coeffsof(R)
    else
        m = varargin[1]
        n = length(varargin) == 1 ? m : varargin[2]
        U = alias(TrigTech, _spherefun_coeffsof(C), Int(n))
        R = alias(TrigTech, _spherefun_coeffsof(R), Int(m))
    end

    if nargout <= 1
        return U * D * transpose(R)
    elseif nargout <= 3
        return U, D, R
    else
        cheb_error("SPHEREFUN:COEFFS:NARGOUT", "Too many output arguments")
    end
end

"""
    X = spherefun_coeffs2vals(U)
    U, S, V = spherefun_coeffs2vals(U, S, V)

Convert a matrix of 2D Fourier coefficients to a matrix of values on the
doubled-up tensor grid (port of the static @spherefun/coeffs2vals.m; the
function is assumed to be real-valued).  With three arguments the low rank
form is converted (U and V are transformed).  Also `coeffs2vals(SphereFun, ...)`.
"""
function spherefun_coeffs2vals(U, varargin...)
    if length(varargin) == 0
        U = coeffs2vals(TrigTech, _sa_asmat(U))
        U = permutedims(coeffs2vals(TrigTech, permutedims(U)))
        U = real(U) # assume function is real-valued
        return U
    elseif length(varargin) == 2
        S = varargin[1]
        V = varargin[2]
        U = coeffs2vals(TrigTech, _sa_asmat(U))
        V = coeffs2vals(TrigTech, _sa_asmat(V))
        return U, S, V
    else
        cheb_error("CHEBFUN:SPHEREFUN:coeffs2vals:inputs",
                   "The number of input arguments should be one or three.")
    end
end
coeffs2vals(::Type{SphereFun}, U, varargin...) = spherefun_coeffs2vals(U, varargin...)

"""
    X = spherefun_vals2coeffs(U)
    U, S, V = spherefun_vals2coeffs(U, S, V)

Convert a matrix of values on the doubled-up tensor grid to 2D Fourier
coefficients (port of the static @spherefun/vals2coeffs.m).  Also
`vals2coeffs(SphereFun, ...)`.
"""
function spherefun_vals2coeffs(U, varargin...)
    if length(varargin) == 0
        U = vals2coeffs(TrigTech, _sa_asmat(U))
        U = permutedims(vals2coeffs(TrigTech, permutedims(U)))
        return U
    elseif length(varargin) == 2
        S = varargin[1]
        V = varargin[2]
        U = vals2coeffs(TrigTech, _sa_asmat(U))
        V = vals2coeffs(TrigTech, _sa_asmat(V))
        return U, S, V
    else
        cheb_error("CHEBFUN:SPHEREFUN:vals2coeffs:inputs",
                   "The number of input arguments should be one or two.")
    end
end
vals2coeffs(::Type{SphereFun}, U, varargin...) = spherefun_vals2coeffs(U, varargin...)

"""
    F = spherefun_coeffs2spherefun(X)

Convert a matrix of 2D Fourier coefficients (in the doubled-up coordinates)
to a SPHEREFUN (port of the static @spherefun/coeffs2spherefun.m).  The
coefficients are assumed to come from a real-valued function with BMC
symmetry.
"""
function spherefun_coeffs2spherefun(X)
    X = _sa_asmat(X)
    m, n = size(X)

    # Make n even so we can use FFTs.
    if mod(n, 2) == 1
        X = [zeros(eltype(X), m, 1) X]
        n = n + 1
    end

    # Make m even so we can use FFTs.
    if mod(m, 2) == 1
        X = [zeros(eltype(X), 1, n); X]
        m = m + 1
    end

    # Convert to values:
    VALS = permutedims(coeffs2vals(TrigTech, permutedims(coeffs2vals(TrigTech, X))))

    # Restrict to the sphere:
    VALS = VALS[[collect(div(m, 2)+1:m); 1], :]

    # Get rid of imaginary parts:
    VALS = real(VALS)

    # Make a spherefun:
    return spherefun(VALS)
end

"""
    g = spherefun_sphf2cartf(f, lam, th, coord = 0)

Evaluate a function `f(x, y, z)` given in Cartesian coordinates at the
points of the unit sphere with spherical coordinates (lam, th) (port of the
static @spherefun/sphf2cartf.m).  `coord = 0` (default) means co-latitude,
`coord = 1` latitude.
"""
function spherefun_sphf2cartf(@nospecialize(f), lam, th, coord = 0)
    if coord == 0
        x = cos.(lam) .* sin.(th)
        y = sin.(lam) .* sin.(th)
        z = cos.(th)
    elseif coord == 1
        x = cos.(lam) .* cos.(th)
        y = sin.(lam) .* cos.(th)
        z = sin.(th)
    else
        cheb_error("SPHEREFUN:sphf2cartf:CoordSysUnknown",
                   "Unknown coordinate system for the sphere.")
    end
    return _spherefun_feval3(f, x, y, z)
end

# MATLAB feval(f, x, y, z) for a function handle or SPHEREFUN.
function _spherefun_feval3(@nospecialize(f), x, y, z)
    if f isa SphereFun
        return feval(f, x, y, z)
    elseif f isa VecOp
        v = f.f(x, y, z)
        return (x isa Number && v isa AbstractArray) ? first(v) : v
    elseif x isa Number && y isa Number && z isa Number
        return f(x, y, z)
    else
        return _sa_tonummat(map((a, b, c) -> f(a, b, c), x, y, z), size(x))
    end
end

# ---------------------------------------------------------- BMC structure ----
# MATLAB f.cols.funs{1}.onefun = tech (a one-piece CHEBFUN with its TECH
# replaced; the point values are not updated).
function _spherefun_setonefun(c::ChebFun, tech)
    c = copy(c)
    fun1 = copy(c.funs[1])
    fun1.onefun = tech
    c.funs = Fun[fun1; c.funs[2:end]]
    return c
end

# MATLAB c.pointValues = v.
function _spherefun_setpointvalues(c::ChebFun, v)
    c = copy(c)
    c.pointValues = v
    return c
end

# Number of columns of a column CHEBFUN (0 if empty; MATLAB size(f, 2)).
_spherefun_ncols(c::ChebFun) = isempty(c) ? 0 : numColumns(c)

# MATLAB [a b c ...] of CHEBFUN objects, skipping empty ones.
function _spherefun_hcat(cs...)
    parts = [c for c in cs if !isempty(c) && _spherefun_ncols(c) > 0]
    isempty(parts) && return ChebFun()
    out = parts[1]
    for k in 2:length(parts)
        out = horzcat(out, parts[k])
    end
    return out
end

# MATLAB f(:, idx) of a column CHEBFUN (an empty CHEBFUN for empty idx).
_spherefun_cols(c::ChebFun, idx) = (isempty(idx) || isempty(c)) ? ChebFun() : extractColumns(c, collect(idx))

# MATLAB [A; B] of pivot location matrices (empties skipped).
function _spherefun_vcatlocs(As...)
    parts = [A for A in As if !isempty(A)]
    isempty(parts) && return zeros(0, 0)
    return reduce(vcat, parts)
end

"""
    f = projectOntoBMCI(f)

Project a SPHEREFUN to have exact BMC-I symmetry, so that it is a
continuous function on the sphere (port of @spherefun/projectOntoBMCI.m).

The projection is orthogonal, i.e., the correction matrix that fixes up the
structure has the smallest 2-norm over all other corrections.  Even part:
the coefficients of the columns must be even (symmetric about the zero
mode) and the sums of the even/odd coefficients must vanish (so the
function is constant at the poles), the rows contain only even modes; odd
part: odd columns, rows with only odd modes.
"""
function projectOntoBMCI(f::SphereFun)
    # Even part
    f = copy(f)
    if !isempty(f.idxPlus)
        feven = copy(f)
        feven.cols = extractColumns(feven.cols, f.idxPlus)
        feven.rows = extractColumns(feven.rows, f.idxPlus)
        feven = _spherefun_projectOntoEvenBMCI(feven)
        f.cols = assignColumns(f.cols, f.idxPlus, feven.cols)
        f.rows = assignColumns(f.rows, f.idxPlus, feven.rows)
    end

    # Odd part
    if !isempty(f.idxMinus)
        fodd = copy(f)
        fodd.cols = extractColumns(fodd.cols, f.idxMinus)
        fodd.rows = extractColumns(fodd.rows, f.idxMinus)
        fodd = _spherefun_projectOntoOddBMCI(fodd)
        f.cols = assignColumns(f.cols, f.idxMinus, fodd.cols)
        f.rows = assignColumns(f.rows, f.idxMinus, fodd.rows)
    end
    return f
end

function _spherefun_projectOntoEvenBMCI(f::SphereFun)
    if isempty(f)
        return f
    end
    f = copy(f)

    #
    # Even part
    #

    X = Matrix(_spherefun_coeffsof(f.cols))
    m, n = size(X)

    # Need to handle the case that the number of rows of the coefficients is
    # even.
    isevenM = false
    if mod(m, 2) == 0
        X[1, :] = 0.5 .* X[1, :]
        X = [X; X[1:1, :]]
        m = m + 1
        isevenM = true
    end

    # First enforce the BMC-I symmetry conditions on the columns, then
    # enforce the conditions that the even coefficient sums and odd
    # coefficient sums are zero (so the function is constant at the poles).
    evenModes = collect(1:n)
    if f.nonZeroPoles
        # The first column is the pole column: only enforce symmetry.
        zeroMode = 1
        C = 0.5 .* (X[1:m, zeroMode] .- X[m:-1:1, zeroMode])
        X[:, zeroMode] = X[:, zeroMode] .- C
        evenModes = collect(2:n)
    end

    if !isempty(evenModes)
        C = 0.5 .* (X[1:m, evenModes] .- X[m:-1:1, evenModes])
        X[:, evenModes] = X[:, evenModes] .- C
        # Now enforce the zero sums.
        X[1:2:m, evenModes] = X[1:2:m, evenModes] .-
            (2 / (m + 1)) .* msum(X[1:2:m, evenModes], 1)
        X[2:2:m, evenModes] = X[2:2:m, evenModes] .-
            (2 / (m - 1)) .* msum(X[2:2:m, evenModes], 1)
    end

    if isevenM
        X[1, :] = X[1, :] .+ X[end, :]
        X = X[1:m-1, :]
    end

    ctechs = real(trigtech(ValsCoeffs(nothing, X)))
    f.cols = _spherefun_setonefun(f.cols, ctechs)

    # Now enforce the even modes in the rows.
    X = Matrix(_spherefun_coeffsof(f.rows))
    n = size(X, 1)
    zeroMode = div(n, 2) + 1
    oddModes = [reverse(collect(zeroMode-1:-2:1)); collect(zeroMode+1:2:n)]
    X[oddModes, :] .= 0
    rtechs = real(trigtech(ValsCoeffs(nothing, X)))
    f.rows = _spherefun_setonefun(f.rows, rtechs)

    f.cols = _spherefun_setpointvalues(f.cols, feval(ctechs, [-1.0, 1.0]))
    f.rows = _spherefun_setpointvalues(f.rows, feval(rtechs, [-1.0, 1.0]))
    return f
end

function _spherefun_projectOntoOddBMCI(f::SphereFun)
    if isempty(f)
        return f
    end
    f = copy(f)

    #
    # Odd part
    #

    X = Matrix(_spherefun_coeffsof(f.cols))
    m = size(X, 1)

    # Need to handle the case that the number of rows of the coefficients is
    # even.
    isevenM = false
    if mod(m, 2) == 0
        X[1, :] = 0.5 .* X[1, :]
        X = [X; X[1:1, :]]
        m = m + 1
        isevenM = true
    end

    # Only enforce the BMC-I symmetry conditions on the columns.
    C = 0.5 .* (X[1:m, :] .+ X[m:-1:1, :])
    X = X .- C

    if isevenM
        X[1, :] = X[1, :] .+ X[end, :]
        X = X[1:m-1, :]
    end

    ctechs = real(trigtech(ValsCoeffs(nothing, X)))
    f.cols = _spherefun_setonefun(f.cols, ctechs)

    # Now enforce the odd modes in the rows.
    X = Matrix(_spherefun_coeffsof(f.rows))
    n = size(X, 1)
    zeroMode = div(n, 2) + 1
    evenModes = [reverse(collect(zeroMode-2:-2:1)); collect(zeroMode:2:n)]
    X[evenModes, :] .= 0
    rtechs = real(trigtech(ValsCoeffs(nothing, X)))
    f.rows = _spherefun_setonefun(f.rows, rtechs)

    f.cols = _spherefun_setpointvalues(f.cols, feval(ctechs, [-1.0, 1.0]))
    f.rows = _spherefun_setpointvalues(f.rows, feval(rtechs, [-1.0, 1.0]))
    return f
end

"""
    f, h = extractPole(f)

Split off the rank-1 term that carries the (nonzero) pole values of a
SPHEREFUN: `h` is that term (an empty SPHEREFUN if the poles are zero) and
`f` the rest (port of @spherefun/extractPole.m).
"""
function extractPole(f::SphereFun)
    if !isempty(f) && f.nonZeroPoles
        h = copy(f)
        h.cols = extractColumns(f.cols, 1)
        h.rows = extractColumns(f.rows, 1)
        h.pivotValues = f.pivotValues[1]
        h.idxPlus = 1
        h.idxMinus = Int[]
        h.pivotLocations = f.pivotLocations[1:1, :]
        f = copy(f)
        if size(f.cols, 2) > 1
            f.cols = extractColumns(f.cols, collect(2:size(f.cols, 2)))
            f.rows = extractColumns(f.rows, collect(2:size(f.rows, 2)))
        else     # Bug in chebfun requires checking for these cases.
            f.cols = ChebFun()
            f.rows = ChebFun()
        end
        f.pivotValues = f.pivotValues[2:end]
        f.idxPlus = f.idxPlus[2:end] .- 1
        f.idxMinus = f.idxMinus .- 1
        f.pivotLocations = f.pivotLocations[2:end, :]
        f.nonZeroPoles = false
    else
        h = SphereFun()
    end
    return f, h
end

"""
    fp, fm = partition(f)

Split a SPHEREFUN into its "plus" (even) and "minus" (odd) parts (port of
@spherefun/partition.m).
"""
function partition(f)
    if !(f isa SphereFun)
        cheb_error("SPHEREFUN:partition:unknown",
                   "Undefined function partition' for input argument of type $(typeof(f)).")
    end
    if isempty(f)
        return SphereFun(), SphereFun()
    end

    id = f.idxPlus
    if isempty(id)
        fp = SphereFun()
    else
        fp = copy(f)
        fp.cols = extractColumns(fp.cols, id)
        fp.rows = extractColumns(fp.rows, id)
        fp.pivotValues = fp.pivotValues[id]
        fp.pivotLocations = fp.pivotLocations[id, :]
        fp.idxPlus = collect(1:length(id))
        fp.idxMinus = Int[]
    end

    id = f.idxMinus
    if isempty(id)
        fm = SphereFun()
    else
        fm = copy(f)
        fm.cols = extractColumns(fm.cols, id)
        fm.rows = extractColumns(fm.rows, id)
        fm.pivotValues = fm.pivotValues[id]
        fm.pivotLocations = fm.pivotLocations[id, :]
        fm.idxMinus = collect(1:length(id))
        fm.idxPlus = Int[]
        fm.nonZeroPoles = false
    end
    return fp, fm
end

"""
    g = combine(g, h)

Combine two SPHEREFUN objects of opposite parity (one with only plus terms,
one with only minus terms) into one (port of @spherefun/combine.m).
"""
function combine(g, h)
    if !(g isa SphereFun) || !(h isa SphereFun)
        cheb_error("CHEBFUN:SPHEREFUN:combine:unknown",
                   "Undefined function 'combine' for input argument of type " *
                   "$(typeof(g)) and $(typeof(h)).")
    end

    if isempty(g)
        return h
    elseif isempty(h)
        return g
    end

    idPlusG = g.idxPlus
    idPlusH = h.idxPlus
    idMinusG = g.idxMinus
    idMinusH = h.idxMinus

    if (!isempty(idPlusG) && !isempty(idMinusG)) || (!isempty(idPlusH) && !isempty(idMinusH))
        cheb_error("CHEBFUN:SPHEREFUN:combine:parity",
                   "Inputs must have opposite parity. Consider using plus")
    end

    pivots = vcat(g.pivotValues[idPlusG], h.pivotValues[idPlusH],
                  g.pivotValues[idMinusG], h.pivotValues[idMinusH])
    cols = _spherefun_hcat(_spherefun_cols(g.cols, idPlusG), _spherefun_cols(h.cols, idPlusH),
                           _spherefun_cols(g.cols, idMinusG), _spherefun_cols(h.cols, idMinusH))
    rows = _spherefun_hcat(_spherefun_cols(g.rows, idPlusG), _spherefun_cols(h.rows, idPlusH),
                           _spherefun_cols(g.rows, idMinusG), _spherefun_cols(h.rows, idMinusH))
    locations = _spherefun_vcatlocs(g.pivotLocations, h.pivotLocations)
    numPlus = length(idPlusG) + length(idPlusH)
    idxPlus = collect(1:numPlus)
    numMinus = length(idMinusG) + length(idMinusH)
    idxMinus = collect((numPlus+1):(numPlus+numMinus))

    g = copy(g)
    g.cols = cols
    g.rows = rows
    g.pivotValues = pivots
    g.pivotLocations = locations
    g.idxPlus = idxPlus
    g.idxMinus = idxMinus
    g.nonZeroPoles = g.nonZeroPoles || h.nonZeroPoles
    return g
end

# ----------------------------------------------------------------- display ---
"""
    disp(f::SphereFun) / show

Display a SPHEREFUN (port of @spherefun/disp.m and display.m).
"""
function Base.show(io::IO, ::MIME"text/plain", F::SphereFun)
    if isempty(F)
        print(io, "    empty spherefun\n")
        return
    end
    len = length(F)       # Numerical rank
    vscl = vscale(F)      # vertical scale
    print(io, "   spherefun object\n")
    print(io, "       domain        rank    vertical scale\n")
    print(io, @sprintf("     unit sphere  %6i          %s\n", len, _spherefun_fmt3g(vscl)))
end
Base.show(io::IO, F::SphereFun) = print(io, isempty(F) ? "empty spherefun" :
                                      "spherefun (rank $(length(F)))")
disp(F::SphereFun) = show(stdout, MIME("text/plain"), F)

# MATLAB '%3.2g'.
_spherefun_fmt3g(x) = @sprintf("%3.2g", x)

# ----------------------------------------------------- unsupported methods ---
"""Indefinite integral of a SPHEREFUN: not supported (port of @spherefun/cumsum.m)."""
Base.cumsum(f::SphereFun, dim::Integer = 1) =
    cheb_error("CHEBFUN:SPHEREFUN:CUMSUM:fail",
               "The indefinite integral is not defined for a spherefun.")

"""Not supported (port of @spherefun/cumsum2.m)."""
cumsum2(f::SphereFun) =
    cheb_error("CHEBFUN:SPHEREFUN:CUMSUM2:fail",
               "The indefinite integral is not supported for a spherefun.")

"""Not supported (port of @spherefun/cumprod.m)."""
Base.cumprod(f::SphereFun) = _spherefun_cumprod_error()
Base.cumprod(f::SphereFun, dim::Integer) = _spherefun_cumprod_error()
_spherefun_cumprod_error() =
    cheb_error("CHEBFUN:SPHEREFUN:CUMPROD:notSupported",
               "Indefinite product integral of a SPHEREFUN not supported.")

"""Not supported (port of @spherefun/lu.m)."""
lu(f::SphereFun, thresh = 0; nargout::Int = 2) =
    cheb_error("CHEBFUN:SPHEREFUN:CUMPROD:notSupported",
               "LU factorization of a SPHEREFUN is not supported.")

"""The domain of a SPHEREFUN cannot be restricted (port of @spherefun/restrict.m)."""
restrict(f::SphereFun, dom) =
    cheb_error("CHEBFUN:SPHEREFUN:RESTRICT:fail",
               "The domain of a spherefun cannot be restricted.")

"""Complex-valued SPHEREFUN objects are not supported (port of @spherefun/complex.m)."""
Base.complex(f::SphereFun) = _spherefun_complex_error()
Base.complex(f::SphereFun, g) = _spherefun_complex_error()
_spherefun_complex_error() =
    cheb_error("CHEBFUN:SPHEREFUN:COMPLEX:notSupported",
               "Complex-valued spherefuns are not supported.")

"""quiver3 is not supported for SPHEREFUN (port of @spherefun/quiver3.m)."""
quiver3Data(f::SphereFun, F, varargin...) =
    cheb_error("CHEBFUN:SPHEREFUN:QUIVER3:notSupported",
               "quiver3 is not yet supported for SPHEREFUN.")

"""Complex conjugate of a (real) SPHEREFUN: f itself (port of @spherefun/conj.m)."""
Base.conj(f::SphereFun) = f

# ----------------------------------------------------------------- vertcat ---
"""
    F = vertcat(f, g, h)  /  [f; g; h]

Vertical concatenation of three SPHEREFUN objects: a SPHEREFUNV (port of
@spherefun/vertcat.m).  `vertcat(f)` returns f.
"""
function vertcat(f1::SphereFun, rest::Union{SeparableApprox,ChebFun2v,Number}...)
    varargin = (f1, rest...)
    if length(varargin) == 1
        return f1
    elseif length(varargin) == 3
        if all(F -> F isa SphereFun, varargin)
            return spherefunv(varargin...)
        else
            cheb_error("SPHEREFUN:vertcat:tooManyComponents",
                       "Only SPHEREFUN objects are valid to concatenate.")
        end
    else
        cheb_error("SPHEREFUN:vertcat:tooManyInputs",
                   "Can only vertically concatenate three SPHEREFUN objects.")
    end
end
Base.vcat(f::SphereFun, rest::Union{SeparableApprox,ChebFun2v,Number}...) = vertcat(f, rest...)
