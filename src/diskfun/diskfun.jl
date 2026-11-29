# Ports of the basic @diskfun methods: feval, subsref, sample, get,
# projectOntoBMCII, extractPole, partition, combine, sampleTest, pol2cartf,
# cart2pol, coeffs2, coeffs2vals, vals2coeffs, coeffs2diskfun, chebcoeffs2,
# domainarea, disp/display, and the wrappers of @separableApprox methods.

# ------------------------------------------------------------------- feval ---
_diskfun_ispolar(flags) = any(p -> _sa_streq(p, "polar"), flags)

# MATLAB [theta, r] = cart2pol(x, y) of numbers or arrays.
_diskfun_cart2pol(x::Number, y::Number) = (atan(y, x), hypot(x, y))
_diskfun_cart2pol(x, y) = (atan.(y, x), hypot.(x, y))

# feval@separableApprox (evaluation in the native (theta, r) coordinates).
_diskfun_fevalsa(f::DiskFun, x, y) = invoke(feval, Tuple{SeparableApprox,Any,Any}, f, x, y)

"""
    feval(f::DiskFun, x, y)             (Cartesian coordinates)
    feval(f::DiskFun, x, y, "cart")
    feval(f::DiskFun, theta, r, "polar")
    feval(f::DiskFun, c::ChebFun)       (along a contour)
    feval(f::DiskFun, :, r)             (angular slice: a trig CHEBFUN in theta)
    feval(f::DiskFun, theta, :)         (radial slice: a CHEBFUN in r on [-1, 1])

Evaluate a DISKFUN at one or more points (port of @diskfun/feval.m).
`feval(f, x, y)` evaluates at points (x, y) in Cartesian coordinates;
with the "polar" flag `(theta, r)` are polar coordinates (central angle in
radians and radius), which must be points in the unit disk.  `feval(f, c)`
with a complex-valued CHEBFUN c (a contour) returns the CHEBFUN of the
values of f along the contour.
"""
function feval(f::DiskFun, c1, c2, flags...)
    # Figure out if Cartesian or polar coordinates should be used.
    iscart = !_diskfun_ispolar(flags)

    if _sa_isnumericarg(c1) && _sa_isnumericarg(c2)   # Eval at a point
        tns = false
        sizec1 = size(c1)
        if ndims(c1) >= 3 && size(c1) == size(c2)
            # x and y are tensors.
            c1 = vec(c1)
            c2 = vec(c2)
            tns = true
        end
        if iscart
            theta, r = _diskfun_cart2pol(c1, c2)   # Convert to polar
            if any(r .> 1 + 1e-8)  # Check for points off disk
                cheb_error("CHEBFUN:DISKFUN:FEVAL:pointsNotOnDisk",
                           "The specified points to evaluate the function do not " *
                           "lie sufficiently close to the unit disk.")
            end
            y = _diskfun_fevalsa(f, theta, r)
        else
            theta = c1
            r = c2
            if any(r .> 1 + 1e-8)  # Check for points off disk
                cheb_error("CHEBFUN:DISKFUN:FEVAL:pointsNotOnDisk",
                           "The specified points to evaluate the function do not " *
                           "lie sufficiently close to the unit disk.")
            end
            y = _diskfun_fevalsa(f, theta, r)
        end
        if tns
            y = reshape(y, sizec1)
        end
        return y
    elseif _sa_iscolon(c1) && _sa_iscolon(c2)          # Return the diskfun
        return f
    elseif _sa_iscolon(c1) && _sa_isnumericarg(c2)     # Angular slice
        rr = reshape(collect(Float64, vec([c2;])), 1, :)
        return chebfun(VecOp(t -> _diskfun_slicevals(f, rr .* cos.(vec(t)), rr .* sin.(vec(t)))),
                       [-pi, pi], "trig")
    elseif _sa_isnumericarg(c1) && _sa_iscolon(c2)     # Radial slice
        tt = reshape(collect(Float64, vec([c1;])), 1, :)
        return chebfun(VecOp(t -> _diskfun_slicevals(f, cos.(tt) .* vec(t), sin.(tt) .* vec(t))))
    else
        cheb_error("CHEBFUN:DISKFUN:feval:argin", "Unknown input feval($(c1),$(c2))")
    end
end

# Values of f at the Cartesian points (X, Y) (n x k matrices) as an n x k matrix.
function _diskfun_slicevals(f::DiskFun, X::AbstractMatrix, Y::AbstractMatrix)
    v = feval(f, X, Y, "cart")
    return v isa Number ? fill(v, size(X)) : reshape(v, size(X))
end

# Eval on a contour parametrized as complex chebfun
function feval(f::DiskFun, c1::ChebFun)
    return chebfun(t -> feval(f, real(feval(c1, t)), imag(feval(c1, t))), c1.domain, "vectorize")
end

"""
    f(x, y), f(x, y, "cart"), f(theta, r, "polar"), f(:, r), f(theta, :), f(:, :)

Port of @diskfun/subsref.m: evaluation in Cartesian (default) or polar
coordinates, radial and angular slices.  `f.prop` returns a property (see
`get`).
"""
function (f::DiskFun)(x, y, flag::Union{AbstractString,Symbol})
    if _sa_streq(flag, "polar")
        return feval(f, x, y, "polar")
    elseif _sa_streq(flag, "cart")
        return feval(f, x, y, "cart")
    end
    cheb_error("CHEBFUN:DISKFUN:subsref:inputs", "Can only evaluate diskfuns at (X,Y) or (TH,R)")
end
Base.getindex(f::DiskFun, x, y, flag::Union{AbstractString,Symbol}) = f(x, y, flag)

function subsref(f::DiskFun, typ::AbstractString, subs...)
    if typ == "()" && length(subs) == 3 && (_sa_streq(subs[3], "polar") || _sa_streq(subs[3], "cart"))
        return f(subs...)
    end
    # Pass to separableApprox.
    return invoke(subsref, Tuple{SeparableApprox,AbstractString,Vararg{Any}}, f, typ, subs...)
end

# ------------------------------------------------------------------ sample ---
"""
    X = sample(f::DiskFun)
    U, D, V = sample(f; nargout = 3)
    X = sample(f, m, n)

Samples a DISKFUN on a tensor product grid (port of @diskfun/sample.m):
the matrix of values of f(theta, r) on the Fourier-Chebyshev grid with m
equispaced points in theta (-pi <= theta < pi) and n Chebyshev points in r
(0 <= r <= 1).  With three outputs the low rank form X = U * D * V.'.
"""
function sample(f::DiskFun, varargin...; nargout::Int = 1)
    # Empty check.
    if isempty(f)
        return Float64[]
    end

    if length(varargin) == 0
        # Get degrees:
        m, n = length(f; nargout = 2)
    elseif length(varargin) == 1
        cheb_error("CHEBFUN:DISKFUN:sample:inputs", "Dimension not specified.")
    else
        m = varargin[1]
        n = varargin[2]
        if (m <= 0) || (n <= 0)
            cheb_error("CHEBFUN:DISKFUN:sample:inputs",
                       "Number of sample points must be positive.")
        end
    end

    # Get the low rank representation for f.
    cols, d, rows = cdr(f; nargout = 3)

    C = _diskfun_samplemat(cols, max(2 * n - 1, 1))
    C = C[n:end, :]

    R = real(_diskfun_samplemat(rows, m))

    # Evaluate:
    if nargout <= 1
        return C * d * transpose(R)
    else
        return C, d, R
    end
end

# MATLAB sample(f, n) of an array-valued CHEBFUN as an n x k matrix.
function _diskfun_samplemat(c::ChebFun, n)
    v = sample(c, n)
    return v isa Number ? fill(v, 1, 1) : (v isa AbstractVector ? reshape(v, :, 1) : v)
end

# ---------------------------------------------------------------- get --------
"""
    get(f::DiskFun, prop)

GET method for the DISKFUN class (port of @diskfun/get.m).  Valid properties:
"domain", "cols", "rows", "pivotValues", "pivotLocations", "idxPlus",
"idxMinus", "nonZeroPoles".
"""
function get(f::DiskFun, propName)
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
    elseif p == "idxPlus"
        return f.idxPlus
    elseif p == "idxMinus"
        return f.idxMinus
    elseif p == "nonZeroPoles"
        return f.nonZeroPoles
    else
        cheb_error("CHEBFUN:DISKFUN:get:propName", "$p is not a valid DISKFUN property.")
    end
end

"""
    domainarea(f::DiskFun)

Area of the disk associated with f: pi (port of @diskfun/domainarea.m).
"""
domainarea(f::DiskFun) = pi

# ---------------------------------------------------------- column helpers ---
# MATLAB F(:, idx) of a column CHEBFUN (an empty CHEBFUN stays empty).
_diskfun_cols(F::ChebFun, idx) = isempty(F) ? F : extractColumns(F, collect(Int, idx))

# MATLAB [A B ...] of CHEBFUNs (empty arguments are removed).
function _diskfun_hcat(args::ChebFun...)
    keep = ChebFun[a for a in args if !isempty(a)]
    isempty(keep) && return ChebFun()
    length(keep) == 1 && return keep[1]
    return horzcat(keep...)
end

# MATLAB [a; b] of pivot locations / pivot values (0x0 empties are ignored).
function _diskfun_vcatlocs(args...)
    keep = [a for a in args if !isempty(a)]
    isempty(keep) && return zeros(0, 2)
    return reduce(vcat, [a isa AbstractVector ? reshape(a, 1, :) : a for a in keep])
end
function _diskfun_vcatvals(args...)
    keep = [vec([a;]) for a in args if !isempty(a)]
    isempty(keep) && return Float64[]
    return reduce(vcat, keep)
end

# f.cols.funs{1}.onefun = tech (a copy of the CHEBFUN with its first FUN's
# ONEFUN replaced; value semantics).
function _diskfun_setonefun(F::ChebFun, tech)
    F = copy(F)
    funs = copy(F.funs)
    fun1 = copy(funs[1])
    fun1.onefun = tech
    funs[1] = fun1
    F.funs = funs
    return F
end

# ------------------------------------------------------- projectOntoBMCII ----
"""
    f = projectOntoBMCII(f::DiskFun)

Projection onto BMC-II symmetry (port of @diskfun/projectOntoBMCII.m): the
orthogonal projection of f onto a function that is

1. even in r for every even wave number in theta,
2. odd in r for every odd wave number in theta.

Additionally, for all but the k=0 mode in theta, the resulting projection
enforces that the diskfun is zero at the origin.  The projection is
orthogonal, i.e., the correction matrix to fix up the structure has the
smallest possible Frobenius norm.
"""
function projectOntoBMCII(f::DiskFun)
    # Even part
    feven = copy(f)
    feven.cols = _diskfun_cols(feven.cols, feven.idxPlus)
    feven.rows = _diskfun_cols(feven.rows, feven.idxPlus)
    feven = _diskfun_projectOntoEvenBMCII(feven)

    # Odd part
    fodd = copy(f)
    fodd.cols = _diskfun_cols(fodd.cols, fodd.idxMinus)
    fodd.rows = _diskfun_cols(fodd.rows, fodd.idxMinus)
    fodd = _diskfun_projectOntoOddBMCII(fodd)

    # Put pieces back together.
    f = copy(f)
    f.cols = assignColumns(f.cols, f.idxPlus, feven.cols)
    f.rows = assignColumns(f.rows, f.idxPlus, feven.rows)

    f.cols = assignColumns(f.cols, f.idxMinus, fodd.cols)
    f.rows = assignColumns(f.rows, f.idxMinus, fodd.rows)
    return f
end

# Project a diskfun to have even BMC-II symmetry, i.e., a diskfun that is
# pi-periodic in theta and even in r. The projection is orthogonal, i.e., the
# correction matrix to fix up the structure has the smallest possible
# Frobenius norm.
function _diskfun_projectOntoEvenBMCII(f::DiskFun)
    # Nothing to project
    if isempty(f)
        return f
    end

    # Operate on the column coefficients first.
    X = copy(f.cols.funs[1].onefun.coeffs)

    # Get size:
    m, n = size(X)

    # First we enforce that the every function in r is even:
    X[2:2:end, :] .= 0

    # The rest of the code now needs to operate on the remaining even,
    # non-zero modes in theta.
    evenModes = 2:n

    if !isempty(evenModes)
        # to enforce that f(r) = 0 for each column function,
        # we want C with smallest 2-norm such that  A*(X(1:2:end, 2:end)+C) = 0,
        # where A =[1 -1 1 -1..] .
        # The solution is
        # C = A'*((A*A')\(A*X)).
        # odd modes in r are zero, they won't contribute.
        even = 1:2:m
        Xe = X[even, evenModes]
        factor = (1 / length(even)) .* (msum(Xe[1:2:end, :], 1) .- msum(Xe[2:2:end, :], 1))
        C = mpower(-1 .* ones(length(even)), collect(2.0:length(even)+1)) .* factor
        # now add C to X
        X[even, evenModes] = Xe .+ C
    end

    ctechs = chebtech2(ValsCoeffs(nothing, X))
    f = copy(f)
    f.cols = _diskfun_setonefun(f.cols, ctechs)

    # Now operate on the rows. The coefficients for the rows of an even BMC-II
    # function should only contain even wave numbers. The projection is to
    # simply zero out the odd wave numbers.
    X = copy(f.rows.funs[1].onefun.coeffs)
    n = size(X, 1)
    zeroMode = div(n, 2) + 1
    oddModes = vcat(reverse(collect(zeroMode-1:-2:1)), collect(zeroMode+1:2:n))
    X[oddModes, :] .= 0
    rtechs = real(trigtech(ValsCoeffs(nothing, X)))
    f.rows = _diskfun_setonefun(f.rows, rtechs)

    # Weird feval behavior in chebfun requires this
    f.cols.pointValues = feval(ctechs, [-1.0, 1.0])
    f.rows.pointValues = feval(rtechs, [-1.0, 1.0])
    return f
end

# Project a diskfun to have odd BMC-II symmetry, i.e., a diskfun that is
# pi-anti-periodic in theta and even in r. The projection is orthogonal, i.e.,
# the correction matrix to fix up the structure has the smallest possible
# Frobenius norm.
function _diskfun_projectOntoOddBMCII(f::DiskFun)
    # Nothing to project
    if isempty(f)
        return f
    end

    # to enforce odd, simply zero out even coeffs:

    # Operate on the column coefficients first to project them onto odd
    # functions.
    X = copy(f.cols.funs[1].onefun.coeffs)
    X[1:2:end, :] .= 0

    ctechs = chebtech2(ValsCoeffs(nothing, X))
    f = copy(f)
    f.cols = _diskfun_setonefun(f.cols, ctechs)

    # Now operate on the rows. The coefficients for the rows of an odd BMC-II
    # function should only contain odd wave numbers. The projection is to
    # simply zero out the even wave numbers.
    X = copy(f.rows.funs[1].onefun.coeffs)
    n = size(X, 1)
    zeroMode = div(n, 2) + 1
    evenModes = vcat(reverse(collect(zeroMode-2:-2:1)), collect(zeroMode:2:n))
    X[evenModes, :] .= 0

    rtechs = real(trigtech(ValsCoeffs(nothing, X)))
    f.rows = _diskfun_setonefun(f.rows, rtechs)

    # Weird feval behavior in chebfun requires this
    f.cols.pointValues = feval(ctechs, [-1.0, 1.0])
    f.rows.pointValues = feval(rtechs, [-1.0, 1.0])
    return f
end

# ------------------------------------------------------------- extractPole ---
"""
    g, h = extractPole(f::DiskFun)

Removes from F the term accounting for non-zero pole/origin (port of
@diskfun/extractPole.m): if F is non-zero at the origin, then G and H are
DISKFUNs such that H is rank 1, G = F - H, and G is zero at the origin.  If
F is zero at the origin then H is an empty DISKFUN.
"""
function extractPole(f::DiskFun)
    if !isempty(f) && f.nonZeroPoles
        h = copy(f)
        # The col and row for the pole is always assumed to be at the first
        # index
        h.cols = f.cols[:, 1]
        h.rows = f.rows[:, 1]
        h.pivotValues = f.pivotValues[1]
        h.idxPlus = [1]
        h.idxMinus = Int[]
        h.pivotLocations = f.pivotLocations[1:1, :]

        # Now remove these rows and columns from f
        f = copy(f)
        if numColumns(f.cols) > 1
            f.cols = extractColumns(f.cols, 2:numColumns(f.cols))
            f.rows = extractColumns(f.rows, 2:numColumns(f.rows))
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
        h = diskfun(nothing)
    end
    return f, h
end

# --------------------------------------------------------------- partition ---
"""
    fp, fm = partition(f::DiskFun)

Partition a DISKFUN into its even/pi-periodic and odd/pi-anti-periodic parts
(port of @diskfun/partition.m): FP has a CDR decomposition such that C is
even and R is pi periodic; FM has a CDR decomposition such that C is odd and
R is pi anti-periodic.
"""
function partition(f::DiskFun)
    if isempty(f)
        return diskfun(), diskfun()
    end

    # Do the even-pi-periodic case first.
    id = f.idxPlus

    if isempty(id)
        fp = diskfun()
    else
        fp = copy(f)
        fp.cols = _diskfun_cols(fp.cols, id)
        fp.rows = _diskfun_cols(fp.rows, id)
        fp.pivotValues = fp.pivotValues[id]
        fp.pivotLocations = fp.pivotLocations[id, :]
        fp.idxPlus = collect(1:length(id))
        fp.idxMinus = Int[]
    end

    # Now the odd case.
    id = f.idxMinus

    if isempty(id)
        fm = diskfun()
    else
        fm = copy(f)
        fm.cols = _diskfun_cols(fm.cols, id)
        fm.rows = _diskfun_cols(fm.rows, id)
        fm.pivotValues = fm.pivotValues[id]
        fm.pivotLocations = fm.pivotLocations[id, :]
        fm.idxMinus = collect(1:length(id))
        fm.idxPlus = Int[]
        fm.nonZeroPoles = false
    end
    return fp, fm
end
partition(f) = cheb_error("DISKFUN:partition:unknown",
                          "Undefined function 'partition' for input argument of type $(typeof(f)).")

# ----------------------------------------------------------------- combine ---
"""
    f = combine(g::DiskFun, h::DiskFun)

Combines two diskfuns together (port of @diskfun/combine.m).  This is
useful when g has a CDR decomposition such that C is even and R is pi
periodic and h has a CDR decomposition such that C is odd and R is pi
anti-periodic (see PARTITION).  Otherwise g + h should be used.
"""
function combine(g::DiskFun, h::DiskFun)
    if isempty(g)
        return h
    elseif isempty(h)
        return g
    end

    idpg = g.idxPlus
    idph = h.idxPlus
    idmg = g.idxMinus
    idmh = h.idxMinus

    # Only combine diskfuns that have one strict type of parity.
    if (!isempty(idpg) && !isempty(idmg)) || (!isempty(idph) && !isempty(idmh))
        cheb_error("CHEBFUN:DISKFUN:combine:parity",
                   "Inputs must have oposite" * "parity. Consider using plus")
    end

    pivots = _diskfun_vcatvals(g.pivotValues[idpg], h.pivotValues[idph],
                               g.pivotValues[idmg], h.pivotValues[idmh])
    cols = _diskfun_hcat(_diskfun_cols(g.cols, idpg), _diskfun_cols(h.cols, idph),
                         _diskfun_cols(g.cols, idmg), _diskfun_cols(h.cols, idmh))
    rows = _diskfun_hcat(_diskfun_cols(g.rows, idpg), _diskfun_cols(h.rows, idph),
                         _diskfun_cols(g.rows, idmg), _diskfun_cols(h.rows, idmh))
    locations = _diskfun_vcatlocs(g.pivotLocations, h.pivotLocations)

    numPlus = length(idpg) + length(idph)
    idxPlus = collect(1:numPlus)
    numMinus = length(idmg) + length(idmh)
    idxMinus = collect((numPlus+1):(numPlus+numMinus))

    # (The sorting of the terms by the size of the pivots is commented out
    # in MATLAB: it may mess up the assumed location of the non-zero pole
    # term for subsequent operations.)

    # Assemble the results into g.
    g = copy(g)
    nzp = g.nonZeroPoles || h.nonZeroPoles
    g.cols = cols
    g.rows = rows
    g.pivotValues = pivots
    g.pivotLocations = locations
    g.idxPlus = idxPlus
    g.idxMinus = idxMinus
    g.nonZeroPoles = nzp
    return g
end
combine(g, h) = cheb_error("CHEBFUN:DISKFUN:combine:unknown",
                           "Undefined function 'combine' for input argument of type " *
                           "$(typeof(g)) and $(typeof(h)).")

# -------------------------------------------------------------- sampleTest ---
"""
    pass = sampleTest(f::DiskFun, sampleOP, tol, flag = false)

Test an evaluation of the input function handle against a DISKFUN (port of
@diskfun/sampleTest.m): both `sampleOP(theta, r)` and f are evaluated at
Halton points of [-pi, pi] x [0, 1] (polar coordinates).  If FLAG is true,
SAMPLEOP is assumed to be unvectorized.
"""
function sampleTest(f::DiskFun, @nospecialize(sampleOP::Union{Function,SeparableApprox}), tol, flag = false)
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
        # Evaluate the op:
        vOp = [_sa_evalscalar(sampleOP, xeval[jj], yeval[jj]) for jj in eachindex(xeval)]
    end

    # for now, we need to restrict the OP to real values:
    vOp = real(vOp)

    # Evaluate the DISKFUN:
    vFun = feval(f, xeval, yeval, "polar")

    # If the TECHS evaluation differs from the op evaluation, SAMPLETEST failed:
    return !(mmaximum(abs.(vec(vOp) .- vec(vFun))) > 100 * tol)
end

# --------------------------------------------------------------- pol2cartf ---
"""
    g = diskfun_pol2cartf(f, th, r)

Wrapper for evaluating f(x, y) in polar coordinates (port of the static
method diskfun.pol2cartf): `f(r .* cos(th), r .* sin(th))`.
"""
diskfun_pol2cartf(f, th::Number, r::Number) = _sa_evalscalar(f, r * cos(th), r * sin(th))
diskfun_pol2cartf(f, th, r) = _sa_evalarrays(f, r .* cos.(th), r .* sin.(th))
diskfun_pol2cartf(f::DiskFun, th, r) = feval(f, r .* cos.(th), r .* sin.(th))
diskfun_pol2cartf(f::DiskFun, th::Number, r::Number) = feval(f, r * cos(th), r * sin(th))

# ---------------------------------------------------------------- cart2pol ---
"""
    F = cart2pol(f::DiskFun)
    F = cart2pol(f::DiskFun, "cdr")

Transforms a DISKFUN F(x, y) in Cartesian coordinates to a CHEBFUN2
F(theta, r) in polar coordinates, -pi <= theta <= pi, 0 <= r <= 1 (port of
@diskfun/cart2pol.m).  With "cdr" the result is defined for -1 <= r <= 1
(equivalent to the CDR decomposition of F).
"""
function cart2pol(f::DiskFun, varargin...)
    # Use the CDR to build a chebfun2 with trigfuns for rows and chebfuns for
    # columns
    c, d, r = cdr(f; nargout = 3)

    # Restrict columns down to r in [0 , 1]:
    if isempty(varargin)
        c = restrict(c, [0, 1])
    end

    # Form a chebfun2
    return mtimes(mtimes(c, d), transpose(r))
end

# ----------------------------------------------------------------- coeffs2 ---
# MATLAB F.coeffs of a (one-piece) CHEBFUN as a matrix.
function _diskfun_coeffs(F::ChebFun)
    C = get(F, "coeffs")
    C isa AbstractArray{Any} && (C = C[1])
    return C isa Number ? fill(C, 1, 1) : (C isa AbstractVector ? reshape(C, :, 1) : C)
end

"""
    X = coeffs2(f::DiskFun)
    C, D, R = coeffs2(f; nargout = 3)
    X = coeffs2(f, m, n)

Fourier--Chebyshev coefficients of a DISKFUN (port of @diskfun/coeffs2.m):
the columns of X are the Chebyshev coefficients and the rows are Fourier
coefficients.  With three outputs, a low rank form of the coefficients.
`coeffs2(f, m, n)` returns bivariate coefficients with n Chebyshev
coefficients in the radial direction and m Fourier coefficients in the
angular direction.
"""
function coeffs2(f::DiskFun, m = nothing, n = nothing; nargout::Int = 1)
    # empty check
    if isempty(f)
        return nothing
    end

    # Calculate the CDR decomposition:
    C, D, R = cdr(f; nargout = 3)

    if m === nothing
        # Find the coefficients of each slice:
        U = _diskfun_coeffs(C)
        R = _diskfun_coeffs(R)
    else
        if n === nothing
            n = m
        end
        # Find the coefficients of each slice:
        U = alias(ChebTech2, _diskfun_coeffs(C), n)
        R = alias(TrigTech, _diskfun_coeffs(R), m)
    end

    # Prepare the output. Keep in low rank form if nargin > 1.
    if nargout <= 1
        return U * D * transpose(R)
    elseif nargout <= 3
        return U, D, R
    else
        cheb_error("DISKFUN:COEFFS:NARGOUT", "Too many output arguments")
    end
end

"""
    X = chebcoeffs2(f::DiskFun)

Bivariate expansion coefficients (port of @diskfun/chebcoeffs2.m, which
calls @separableApprox/chebcoeffs2.m).
"""
chebcoeffs2(f::DiskFun; nargout::Int = 1) =
    invoke(chebcoeffs2, Tuple{SeparableApprox}, f; nargout = nargout)

# --------------------------------------------------- coeffs2vals/vals2coeffs -
"""
    V = diskfun_coeffs2vals(U)
    U, S, V = diskfun_coeffs2vals(C, D, R)

Convert a matrix of Chebyshev-Fourier coefficients to values (port of the
static method diskfun.coeffs2vals): the values are samples on a doubled up
tensor polar grid of Chebyshev points in the radial direction on [-1, 1]
and equispaced points in the angular direction on [-pi, pi).  With three
inputs everything is kept in low rank form (C*D*R.' is the coefficient
matrix).
"""
function diskfun_coeffs2vals(U, varargin...)
    if length(varargin) == 0
        U = coeffs2vals(ChebTech2, _sa_asmat(U))
        U = transpose(coeffs2vals(TrigTech, _diskfun_tomat(transpose(U))))
        U = real(U)   # assume function is real-valued
        return Matrix(U)
    elseif length(varargin) == 2
        S = varargin[1]
        V = varargin[2]
        U = coeffs2vals(ChebTech2, _sa_asmat(U))
        V = coeffs2vals(TrigTech, _sa_asmat(V))
        return U, S, V
    else
        cheb_error("CHEBFUN:DISKFUN:coeffs2vals:inputs",
                   "The number of input arguments should be one or three.")
    end
end

"""
    V = diskfun_vals2coeffs(U)
    U, S, V = diskfun_vals2coeffs(U, S, V)

Convert a matrix of values on a tensor Chebyshev-Fourier grid to
Chebyshev-Fourier coefficients (port of the static method
diskfun.vals2coeffs); with three inputs the low rank form is kept.
"""
function diskfun_vals2coeffs(U, varargin...)
    if length(varargin) == 0
        U = vals2coeffs(ChebTech2, _sa_asmat(U))
        U = transpose(vals2coeffs(TrigTech, _diskfun_tomat(transpose(U))))
        return Matrix(U)
    elseif length(varargin) == 2
        S = varargin[1]
        V = varargin[2]
        U = vals2coeffs(ChebTech2, _sa_asmat(U))
        V = vals2coeffs(TrigTech, _sa_asmat(V))
        return U, S, V
    else
        cheb_error("CHEBFUN:DISKFUN:vals2coeffs:inputs",
                   "The number of input arguments should be one or two.")
    end
end

_diskfun_tomat(A::Number) = fill(A, 1, 1)
_diskfun_tomat(A::AbstractVector) = reshape(collect(A), :, 1)
_diskfun_tomat(A::AbstractMatrix) = Matrix(A)

"""
    F = diskfun_coeffs2diskfun(X)

Convert a matrix of Chebyshev-Fourier coefficients to a diskfun (port of
the static method diskfun.coeffs2diskfun): F has the Chebyshev-Fourier
matrix of coefficients X.
"""
function diskfun_coeffs2diskfun(X)
    X = _diskfun_tomat(X)
    # To get the correct doubled-up grid, we can only accept certain coeff
    # matrix sizes:

    # Get size:
    m, n = size(X)

    # If n is odd, then make it even.
    if mod(n, 2) == 1
        X = hcat(zeros(eltype(X), m, 1), X)
    end

    # If m is even, we need it to be odd:
    if mod(m, 2) == 0
        m = m + 1
        X = alias(ChebTech2, X, m)
    end

    # Convert to values on the grid.
    vals = transpose(coeffs2vals(TrigTech, _diskfun_tomat(transpose(coeffs2vals(ChebTech2, X)))))

    # Assume that the function is real-valued.
    vals = real(vals)

    # Restrict to the region of interest.
    vals = Matrix(vals[div(m, 2)+1:m, :])

    # Finally, make a diskfun object out of the values.
    return diskfun(vals)
end

# ------------------------------------------------------------ display -------
function Base.show(io::IO, F::DiskFun)
    # Get display style and remove trivial empty DISKFUN case.
    if isempty(F)
        print(io, "    empty diskfun\n")
        return
    end
    # Get information that we want to display:
    len = length(F)                          # Numerical rank
    vscl = vscale(F)                         # vertical scale
    # Display the information:
    print(io, "     diskfun object \n")
    print(io, "       domain        rank    vertical scale\n")
    @printf(io, "      unit disk   %6i          %3.2g\n", len, vscl)
end
Base.show(io::IO, ::MIME"text/plain", F::DiskFun) = show(io, F)
