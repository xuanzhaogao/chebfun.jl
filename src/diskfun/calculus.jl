# Ports of the calculus methods of @diskfun: sum, sum2, integral2, quad2d,
# integral, mean, median, cumsum, cumsum2, cumprod, diag, trace, diff, diffx,
# diffy, gradient, grad, laplacian, lap, biharm, biharmonic, curl.

# ------------------------------------------------------------------- sum -----
"""
    sum(f::DiskFun)
    sum(f::DiskFun, dim)

Definite integration of a DISKFUN in polar coordinates (port of
@diskfun/sum.m).  `sum(f)` (dim = 1) integrates in the radial direction
(with the measure r dr): the result is a CHEBFUN in theta.  `sum(f, 2)`
integrates in the angular direction: a row CHEBFUN in r on [-1, 1].
"""
function Base.sum(f::DiskFun, dim::Integer = 1)
    if isempty(f)
        return Float64[]
    end

    cols, D, rows = cdr(f; nargout = 3)
    dom = f.domain

    if dim == 1
        r = chebfun(x -> x)
        cols = times(r, cols)
        cols = restrict(cols, [0, 1])
        f = mtimes(rows, transpose(_diskfun_rowmat(sum(cols)) * D))
        if f isa ChebFun
            f = simplify(f, nothing, "globaltol")
        else
            f = transpose(chebfun(f, dom[1:2]))
        end
    elseif dim == 2
        f = mtimes(cols, D * transpose(_diskfun_rowmat(sum(rows))))
        if f isa ChebFun
            f = simplify(transpose(f), nothing, "globaltol")
        else
            f = chebfun(f, dom[3:4])
        end
    else
        cheb_error("CHEBFUN:DISKFUN:sum:unknown",
                   "Undefined function 'sum' for that dimension")
    end
    return f
end

_diskfun_rowmat(s::Number) = fill(s, 1, 1)
_diskfun_rowmat(s::AbstractVector) = reshape(collect(s), 1, :)
_diskfun_rowmat(s::AbstractMatrix) = Matrix(s)

"""
    v = sum2(f::DiskFun)

Double integral of a DISKFUN over the unit disk (port of @diskfun/sum2.m).
Only the even/pi-periodic terms contribute.
"""
function sum2(f::DiskFun)
    if isempty(f)
        return 0.0
    end
    cols, d, rows = cdr(f; nargout = 3)

    if isempty(f.idxPlus)
        return 0.0
    end

    cols = _diskfun_cols(cols, f.idxPlus)
    rows = _diskfun_cols(rows, f.idxPlus)
    d = permutedims(diag(d[f.idxPlus, f.idxPlus]))

    intRows = _diskfun_rowmat(sum(rows))

    measure = chebfun(r -> r, [-1, 1])

    cols = times(cols, mtimes(measure, ones(1, numColumns(cols))))

    intCols = _diskfun_rowmat(sum(cols, [0, 1]))

    return msum(vec(d .* intRows .* intCols))
end

"""
    I = integral2(f::DiskFun)
    I = integral2(f::DiskFun, a, b, c, d)

Double integral of a DISKFUN over the disk, or over the polar region
a <= theta <= b, c <= r <= d (port of @diskfun/integral2.m: calls quad2d).
"""
integral2(f::DiskFun, varargin...) = quad2d(f, varargin...)

"""
    I = quad2d(f::DiskFun)
    I = quad2d(f::DiskFun, a, b, c, d)

Complete definite integral of a DISKFUN over the disk, or over the polar
rectangle a <= theta <= b, c <= r <= d (port of @diskfun/quad2d.m).
"""
function quad2d(f::DiskFun, varargin...)
    if isempty(f)
        return 0.0
    end
    dom = f.domain

    if isempty(varargin)
        return sum2(f)
    end
    a, b, c, d = varargin[1], varargin[2], varargin[3], varargin[4]
    if (a < dom[1]) || (b > dom[2]) || (c < dom[3]) || (d > dom[4])
        cheb_error("CHEBFUN:DISKFUN:quad2d:domain",
                   "Can only integrate within the DISKFUN's domain")
    end
    f = cart2pol(f, "cdr")
    cols, _, rows = cdr(f; nargout = 3) # calling cdr after cart2pol makes D = diag(1,1,1,1..1)

    cols = restrict(cols, [c, d])
    rows = restrict(rows, [a, b])

    intRows = _diskfun_rowmat(sum(rows, [a, b]))

    measure = chebfun(r -> r, [c, d])

    cols = times(cols, mtimes(measure, ones(1, numColumns(cols))))

    intCols = _diskfun_rowmat(sum(cols, [c, d]))

    return msum(vec(intRows .* intCols))
end

"""
    I = integral(f::DiskFun)
    I = integral(f::DiskFun, "unitcircle")
    I = integral(f::DiskFun, c::ChebFun)

Complete definite integral of a DISKFUN (port of @diskfun/integral.m):
`integral(f)` is the double integral over the disk; with "unitcircle" or a
complex-valued CHEBFUN c, the line integral of f along the unit circle /
the contour c.  Other arguments are passed to integral2.
"""
function integral(f::DiskFun, varargin...)
    if isempty(f)
        return 0.0
    end

    if isempty(varargin)
        return integral2(f)
    end
    if _sa_isstr(varargin[1])
        if lowercase(String(varargin[1])) == "unitcircle"
            c = chebfun(t -> exp(1im * t), [-pi, pi])
        else
            cheb_error("CHEBFUN:DISKFUN:INTEGRAL:unrecognizedType",
                       "Unrecognized line integral type.  Did you mean \"unitcircle\"")
        end
    else
        c = varargin[1]
    end
    if !(c isa ChebFun)
        return integral2(f, varargin...)
    else                            # Line integral over a CHEBFUN
        c = plus(c, floatmin(Float64) * 1im)
        return sum(times(feval(f, c), abs(diff(c))))
    end
end

"""
    s = mean(f::DiskFun)
    s = mean(f::DiskFun, dim)

Average or mean value of a DISKFUN in polar coordinates (port of
@diskfun/mean.m): dim = 1 averages in the radial direction (including the
measure of the disk), dim = 2 in the angular direction.
"""
function mean(f::DiskFun, dim::Integer = 1)
    if isempty(f)
        return ChebFun()
    end

    s = sum(f, dim)
    if dim == 1
        return s # Mean in the radial direction (default)
    elseif dim == 2
        return mrdivide(s, 2 * pi) # Mean in the angular direction
    else
        cheb_error("CHEBFUN:DISKFUN:mean:dim", "dim must be 1 or 2.")
    end
end

"""
    g = median(f::DiskFun)
    g = median(f::DiskFun, dim)

Median of a DISKFUN along one variable (port of @diskfun/median.m): computed
from F(theta, r) in polar coordinates on [-pi, pi] x [0, 1] (see
SEPARABLEAPPROX median).
"""
function median(f::DiskFun, varargin...)
    if isempty(f)
        return Float64[]
    end
    f = cart2pol(f) # gives back polar f restricted to [-pi pi 0 1]
    return median(f, varargin...)
end

"""
    cumsum(f::DiskFun), cumsum2(f::DiskFun), cumprod(f::DiskFun)

The indefinite integral (product integral) is not defined for a diskfun:
these throw an error (ports of @diskfun/cumsum.m, cumsum2.m, cumprod.m).
"""
Base.cumsum(f::DiskFun, dim::Integer = 1) =
    cheb_error("CHEBFUN:DISKFUN:CUMSUM:fail",
               "The indefinite integral is not defined for a diskfun.")
cumsum2(f::DiskFun, varargin...) =
    cheb_error("CHEBFUN:DISKFUN:CUMSUM2:fail",
               "The indefinite integral is not supported for a diskfun.")
Base.cumprod(f::DiskFun) =
    cheb_error("CHEBFUN:DISKFUN:CUMPROD:notSupported",
               "Indefinite product integral of a DISKFUN not supported.")
Base.cumprod(f::DiskFun, dim::Integer) = cumprod(f)

"""
    F = diag(f::DiskFun)
    F = diag(f::DiskFun, c)

Diagonal of a DISKFUN (port of @diskfun/diag.m): the CHEBFUN on [-1, 1]
representing f along the line through the origin at angle c (default
c = pi/4), i.e. F(r) = f(c, r) in polar coordinates.  |c| must be less than
pi.
"""
function diag(f::DiskFun, varargin...)
    if isempty(f)
        return ChebFun()
    end

    if isempty(varargin)
        return feval(f, pi / 4, :, "polar")
    else
        c = varargin[1]
        if abs(c) >= pi
            cheb_error("CHEBFUN:DISKFUN:diag:angleOutOfRange",
                       "Diagonal parameter must be between -pi and pi.")
        else
            return feval(f, varargin[1], :, "polar")
        end
    end
end

"""
    tr = trace(f::DiskFun)

Integral of a DISKFUN along its diagonal, i.e. the radial slice at
theta = pi/4 (port of @diskfun/trace.m).
"""
function trace(f::DiskFun)
    if isempty(f)
        return Float64[]
    end
    return sum(feval(f, pi / 4, :))
end
LinearAlgebra.tr(f::DiskFun) = trace(f)

# ------------------------------------------------------------------- diff ----
"""
    f = diff(f::DiskFun)
    f = diff(f::DiskFun, dim)
    f = diff(f::DiskFun, dim, K)

Derivative of a DISKFUN in Cartesian coordinates (port of
@diskfun/diff.m).  dim = 1 (default) differentiates with respect to x,
dim = 2 with respect to y; K is the order of the derivative (implemented as
repeated differentiation).
"""
function Base.diff(f::DiskFun, dim = 1, K = 1)
    if isempty(f)
        return diskfun()
    end

    # Parse user inputs:
    if dim != 1 && dim != 2
        cheb_error("DISKFUN:DIFF:DIM", "Unrecognized coordinate dimension.")
    end

    if abs(K - mround(K)) > eps()
        cheb_error("DISKFUN:DIFF:DIFFORDER", "Fractional derivatives not allowed.")
    end
    K = mround(Int, K)

    # Implement higher derivatives as repeated (iterated) differentiation
    for j in 1:K
        f = _diskfun_onediff(f, dim)
    end
    return f
end

# TODO: This code will not work for complex valued diskfuns, if we ever
# allow them.
function _diskfun_onediff(f::DiskFun, dim)
    # Make sure f has as short a length as possible.
    f = simplify(f)

    # We are going to work at the tech level to make things faster.
    C, _, R = cdr(f; nargout = 3)

    # Do everything with even length columns since then no special
    # modifications are required for dividing by rho series expansion.
    parity = mod(length(C), 2)
    n = length(C) + parity
    m = length(R)

    # The variable coefficients in the definitions of the derivatives means
    # that the length of the columns and rows will increase by one wave number
    # after taking the derivatives with respect to x and y.
    m = m + 2
    n = n + 2

    # Matrices for multiplying by sin(theta), cos(theta) and 1/r in
    # coefficient space.
    Msinm = 0.5im .* spdiagm(-1 => fill(-1.0, m - 1), 1 => fill(1.0, m - 1))
    Mcosm = 0.5 .* spdiagm(-1 => fill(1.0, m - 1), 1 => fill(1.0, m - 1))
    Mn = ultraS_multmat(n, [0; 1], 0)

    # Work at the tech level to make things faster.
    ctechs = copy(C.funs[1].onefun)
    rtechs = copy(R.funs[1].onefun)

    # Alias to get the extra zeros in place.
    ctechs.coeffs = alias(ChebTech2, ctechs.coeffs, n)
    rtechs.coeffs = alias(TrigTech, rtechs.coeffs, m)
    # (A TRIGTECH also stores its values; MATLAB keeps the old ones here,
    # only the coefficients are used below.)

    # Compute the derivatives.
    dCdr = diff(ctechs)
    dRdth_coeffs = diff(rtechs).coeffs ./ pi

    # 1/r*col
    rinv = _diskfun_tridiagsolve(Mn, ctechs.coeffs)

    if dim == 1 # d/dx
        # CDR for -1/r.*sin(th).*d/dth
        C1 = rinv
        R1 = (-Msinm) * dRdth_coeffs

        # CDR for cos(th).*d/dr
        C2 = dCdr.coeffs
        R2 = Mcosm * rtechs.coeffs
    else  # d/dy
        # CDR for 1/r.*cos(th).*d/dth
        C1 = rinv
        R1 = Mcosm * dRdth_coeffs

        # CDR for sin(th).*d/dr
        C2 = dCdr.coeffs
        R2 = Msinm * rtechs.coeffs
    end

    # Put pieces back together
    f1 = copy(f)
    c1techs = chebtech2(ValsCoeffs(nothing, C1))
    f1.cols = _diskfun_setonefun(f1.cols, c1techs)
    r1techs = real(trigtech(ValsCoeffs(nothing, R1)))
    f1.rows = _diskfun_setonefun(f1.rows, r1techs)

    # Parity changes
    temp = f1.idxPlus
    f1.idxPlus = f1.idxMinus
    f1.idxMinus = temp

    f2 = copy(f)
    c2techs = chebtech2(ValsCoeffs(nothing, C2))
    f2.cols = _diskfun_setonefun(f2.cols, c2techs)
    r2techs = real(trigtech(ValsCoeffs(nothing, R2)))
    f2.rows = _diskfun_setonefun(f2.rows, r2techs)

    # Parity changes
    temp = f2.idxPlus
    f2.idxPlus = f2.idxMinus
    f2.idxMinus = temp

    # Compression plus may not preserve the expansion properties we want.
    # So we sample each piece add them together and construct a diskfun.
    # TODO: Fix this so everything is done in coefficient space, like this
    # f = f1 + f2;

    # Constructor requires even m
    m = m + mod(m, 2)

    return diskfun(sample(f1, m, div(n, 2) + 1) .+ sample(f2, m, div(n, 2) + 1))
end

# MATLAB A \ B for the sparse tridiagonal multiplication matrix A (MATLAB's
# sparse backslash uses the tridiagonal solver).
function _diskfun_tridiagsolve(A, B)
    T = Tridiagonal(Vector{Float64}(diag(A, -1)), Vector{Float64}(diag(A)),
                    Vector{Float64}(diag(A, 1)))
    return T \ Matrix(B)
end

"""
    g = diffx(f::DiskFun, n = 1)

Differentiate a DISKFUN with respect to x: `diff(f, 1, n)` (port of
@diskfun/diffx.m).
"""
diffx(f::DiskFun, n = 1) = diff(f, 1, n)

"""
    g = diffy(f::DiskFun, n = 1)

Differentiate a DISKFUN with respect to y: `diff(f, 2, n)` (port of
@diskfun/diffy.m).
"""
diffy(f::DiskFun, n = 1) = diff(f, 2, n)

"""
    G = gradient(f::DiskFun)

Numerical gradient of a DISKFUN, returned as a DISKFUNV (port of
@diskfun/gradient.m).
"""
function gradient(f::DiskFun; nargout::Int = 1)
    # Empty check.
    if isempty(f)
        return diskfunv()
    end

    fx = diff(f, 1)   # diff in x-variable
    fy = diff(f, 2)   # diff in y-variable

    return diskfunv(fx, fy)
end

"""
    G = grad(f::DiskFun)

Numerical gradient of a DISKFUN as a DISKFUNV; shorthand for `gradient`
(port of @diskfun/grad.m).
"""
grad(f::DiskFun; nargout::Int = 1) = gradient(f)

"""
    L = laplacian(f::DiskFun)

Scalar laplacian of a DISKFUN (port of @diskfun/laplacian.m):
diff(f, 1, 2) + diff(f, 2, 2).
"""
laplacian(f::DiskFun) = plus(diff(f, 1, 2), diff(f, 2, 2))

"""
    L = lap(f::DiskFun)

Laplacian of a DISKFUN; shorthand for `laplacian` (port of @diskfun/lap.m).
"""
lap(f::DiskFun) = laplacian(f)

"""
    B = biharm(f::DiskFun)

Biharmonic operator applied to a DISKFUN, implemented as the laplacian of
the laplacian (port of @diskfun/biharm.m).
"""
biharm(f::DiskFun) = laplacian(laplacian(f))

"""
    B = biharmonic(f::DiskFun)

Biharmonic operator applied to a DISKFUN (port of @diskfun/biharmonic.m).
"""
biharmonic(f::DiskFun) = biharm(f)

"""
    G = curl(f::DiskFun)

Numerical curl of a scalar DISKFUN times the normal to the disk, i.e.
curl([0 0 F]) = (F_y, -F_x), returned as a DISKFUNV (port of
@diskfun/curl.m).  This is different from the curl of a DISKFUNV.
"""
function curl(f::DiskFun)
    # Empty check.
    if isempty(f)
        return diskfunv()
    end
    # Curl of F is curl(0, 0,F) = (F_y, -F_x)
    return diskfunv(diff(f, 2), uminus(diff(f, 1)))
end
