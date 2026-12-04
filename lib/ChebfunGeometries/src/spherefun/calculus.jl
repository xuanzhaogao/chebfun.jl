# Ports of the calculus, norm and linear-algebra methods of @spherefun:
# sum, sum2, integral, integral2, mean, diff, laplacian, lap, biharm,
# biharmonic, gradient, grad, curl, norm, svd, BMCsvd, minandmax2.

# --------------------------------------------------------------------- sum ---
"""
    g = sum(f::SphereFun, dim = 1)

Definite integration of a SPHEREFUN in one variable (port of
@spherefun/sum.m): `dim = 1` integrates over the latitude (theta, including
the area element sin(theta)) and returns a row CHEBFUN in lambda; `dim = 2`
integrates over the longitude and returns a CHEBFUN in theta on [0, pi].
"""
function Base.sum(f::SphereFun, dim::Integer = 1)
    # Empty check:
    if isempty(f)
        return nothing
    end

    cols, D, rows = cdr(f; nargout = 3)
    dom = f.domain

    if dim == 1
        # Integrate over the latitude (theta) direction (default).  The
        # integral of cos(k*theta)*sin(theta) over [0, pi] is 2/(1-k^2) for
        # even k and zero for odd k.
        a, _ = trigcoeffs(cols; nargout = 2)
        a = _sa_asmat(a)
        k = collect(0:size(a, 1)-1)
        intFactor = 2 ./ (1 .- k[1:2:end] .^ 2)
        intCols = msum(a[1:2:end, :] .* intFactor, 1)
        out = mtimes(rows, transpose(_sa_asmat(intCols * D)))
        if out isa ChebFun
            return simplify(transpose(out), nothing, "globaltol")
        else
            return transpose(chebfun(out, dom[1:2]))
        end
    elseif dim == 2
        # Integrate over the longitude (lambda) direction.
        out = mtimes(cols, D * transpose(_sa_asmat(sum(rows))))
        if out isa ChebFun
            out = simplify(out, nothing, "globaltol")
            return restrict(out, [0.0, pi])
        else
            return chebfun(out, [0.0, pi])
        end
    else
        cheb_error("CHEBFUN:SPHEREFUN:sum:unknown",
                   "Undefined function 'sum' for that dimension")
    end
end

"""
    v = sum2(f::SphereFun)

Definite integral of a SPHEREFUN over the unit sphere (port of
@spherefun/sum2.m).  Only the plus (even) terms contribute.
"""
function sum2(f::SphereFun)
    cols, d, rows = cdr(f; nargout = 3)

    # If there are no plus terms then the integral is zero
    if isempty(f.idxPlus)
        return 0.0
    end

    cols = extractColumns(cols, f.idxPlus)   # Just keep the plus terms
    rows = extractColumns(rows, f.idxPlus)
    d = transpose(diag(d[f.idxPlus, f.idxPlus]))

    # The integral of the rows (in lambda):
    intRows = _sa_asmat(sum(rows))

    # The integral of the columns (in theta, with the area element sin(theta)):
    a, _ = trigcoeffs(cols; nargout = 2)
    a = _sa_asmat(a)
    k = collect(0:size(a, 1)-1)
    intFactor = 2 ./ (1 .- k[1:2:end] .^ 2)
    intCols = msum(a[1:2:end, :] .* intFactor, 1)

    return msum(vec(rowmat(d) .* rowmat(intRows) .* rowmat(intCols)))
end

"""Definite integral of a SPHEREFUN over the sphere (port of @spherefun/integral2.m)."""
integral2(f::SphereFun, c = nothing) = sum2(f)

"""Definite integral of a SPHEREFUN over the sphere (port of @spherefun/integral.m)."""
integral(f::SphereFun, varargin...) = sum2(f)

"""
    s = mean(f::SphereFun, dim = 1)

Average of a SPHEREFUN along the latitude (dim = 1, default) or longitude
(dim = 2) direction (port of @spherefun/mean.m).
"""
function mean(f::SphereFun, dim::Integer = 1)
    # Empty check:
    if isempty(f)
        return ChebFun()
    end
    s = sum(f, dim)
    if dim == 1
        return mrdivide(s, pi)       # Mean in the latitude direction (default)
    elseif dim == 2
        return mrdivide(s, 2 * pi)   # Mean in the longitude direction
    else
        cheb_error("CHEBFUN:SPHEREFUN:mean:dim",
                   "Mean not in longitude (LAMBDA) or latitude (THETA) direction.")
    end
end

# -------------------------------------------------------------------- diff ---
"""
    g = diff(f::SphereFun, dim = 1, K = 1)

Tangential derivative of a SPHEREFUN in Cartesian coordinates (port of
@spherefun/diff.m): `dim = 1, 2, 3` is the x-, y- or z-component of the
surface gradient, applied K times.
"""
function Base.diff(f::SphereFun, dim = 1, K = 1)
    # Check for empty:
    if isempty(f)
        return f
    end

    if dim != 1 && dim != 2 && dim != 3
        cheb_error("SPHEREFUN:DIFF:DIM", "Unrecognized coordinate dimension.")
    end

    if abs(K - mround(K)) > eps()
        cheb_error("SPHEREFUN:DIFF:DIFFORDER", "Fractional derivatives not allowed.")
    end
    K = Int(mround(K))

    for j in 1:K
        f = _spherefun_onediff(f, dim)
    end
    return f
end

# The derivative is computed in coefficient space (spherical coordinates):
#   d/dx = -sin(lam)/sin(th) d/dlam + cos(lam)cos(th) d/dth,
#   d/dy =  cos(lam)/sin(th) d/dlam + sin(lam)cos(th) d/dth,
#   d/dz = -sin(th) d/dth.
function _spherefun_onediff(f::SphereFun, dim)
    # Simplify first to get the most compressed representation.
    f = simplify(f)

    C, _, R = cdr(f; nargout = 3)

    # We will use a technique that requires the number of columns to be even.
    n = length(C) + mod(length(C), 2)
    if dim != 3
        m = length(R) + 2  # Pad rows
    else
        m = length(R)
    end
    n = n + 2 # Pad columns

    # Matrices for multiplying by sin and cos in the Fourier basis.
    Msinn = _spherefun_tridiag(n, -0.5im, 0.5im)
    Msinm = _spherefun_tridiag(m, -0.5im, 0.5im)
    Mcosn = _spherefun_tridiag(n, 0.5, 0.5)
    Mcosm = _spherefun_tridiag(m, 0.5, 0.5)

    # Work at the tech level to make things faster.
    ctechs = copy(C.funs[1].onefun)
    rtechs = copy(R.funs[1].onefun)
    # Alias the coefficients:
    ctechs.coeffs = alias(TrigTech, ctechs.coeffs, n)
    rtechs.coeffs = alias(TrigTech, rtechs.coeffs, m)

    # Compute the derivatives of the columns and rows (the techs live on
    # [-1, 1], the functions on [-pi, pi]):
    dCdth = mrdivide(diff(ctechs), Float64(pi))
    dRdlam = mrdivide(diff(rtechs), Float64(pi))

    if dim == 1 || dim == 2
        if dim == 1 # x
            # Compute the first part of the derivative: -sin(lam)/sin(th) d/dlam
            C_cfs = ctechs.coeffs
            C1 = Msinn \ C_cfs
            R1 = -(Msinm * dRdlam.coeffs)
            # Second part: cos(lam)cos(th) d/dth
            C2 = Mcosn * dCdth.coeffs
            R2 = Mcosm * rtechs.coeffs
        else # y
            # Compute the first part of the derivative: cos(lam)/sin(th) d/dlam
            C_cfs = ctechs.coeffs
            C1 = Msinn \ C_cfs
            R1 = Mcosm * dRdlam.coeffs
            # Second part: sin(lam)cos(th) d/dth
            C2 = Mcosn * dCdth.coeffs
            R2 = Msinm * rtechs.coeffs
        end

        # Put the two pieces together.  The parity of the terms is swapped
        # by the derivative.
        f1 = copy(f)
        c1techs = real(trigtech(ValsCoeffs(nothing, C1)))
        f1.cols = _spherefun_setonefun(f1.cols, c1techs)
        r1techs = real(trigtech(ValsCoeffs(nothing, R1)))
        f1.rows = _spherefun_setonefun(f1.rows, r1techs)
        temp = f1.idxPlus
        f1.idxPlus = f1.idxMinus
        f1.idxMinus = temp

        f2 = copy(f)
        c2techs = real(trigtech(ValsCoeffs(nothing, C2)))
        f2.cols = _spherefun_setonefun(f2.cols, c2techs)
        r2techs = real(trigtech(ValsCoeffs(nothing, R2)))
        f2.rows = _spherefun_setonefun(f2.rows, r2techs)
        temp = f2.idxPlus
        f2.idxPlus = f2.idxMinus
        f2.idxMinus = temp

        # Sample and construct (the rank may increase):
        m = m + mod(m, 2)
        return spherefun(sample(f1, m, div(n, 2) + 1) .+ sample(f2, m, div(n, 2) + 1))
    else
        # d/dz = -sin(th) d/dth: the parity does not change.
        C1 = -(Msinn * dCdth.coeffs)
        R1 = rtechs.coeffs
        f = copy(f)
        c1techs = real(trigtech(ValsCoeffs(nothing, C1)))
        f.cols = _spherefun_setonefun(f.cols, c1techs)
        r1techs = real(trigtech(ValsCoeffs(nothing, R1)))
        f.rows = _spherefun_setonefun(f.rows, r1techs)
        f.cols = _spherefun_setpointvalues(f.cols, feval(c1techs, [-1.0, 1.0]))
        f.rows = _spherefun_setpointvalues(f.rows, feval(r1techs, [-1.0, 1.0]))
        return f
    end
end

# MATLAB a*spdiags(ones(n,1)*[-1, 1], [-1 1], n, n) etc.: the n x n tridiagonal
# matrix with zero diagonal, `lo` on the subdiagonal and `up` on the
# superdiagonal.
function _spherefun_tridiag(n::Integer, lo, up)
    T = promote_type(typeof(lo), typeof(up))
    return Tridiagonal(fill(T(lo), n - 1), zeros(T, n), fill(T(up), n - 1))
end

"""
    L = laplacian(f::SphereFun)

Laplace-Beltrami operator of a SPHEREFUN (port of @spherefun/laplacian.m):
the sum of the second tangential derivatives in x, y and z.
"""
function laplacian(f::SphereFun)
    fxx = diff(f, 1, 2)
    fyy = diff(f, 2, 2)
    fzz = diff(f, 3, 2)

    mxx, nxx = length(fxx; nargout = 2)
    myy, nyy = length(fyy; nargout = 2)
    mzz, nzz = length(fzz; nargout = 2)
    m = max(mxx, myy, mzz)
    n = max(nxx, nyy, nzz)

    # Need even number of samples in the longitude (rows) direction.
    m = m + mod(m, 2)
    n = n + mod(n, 2)

    return spherefun(sample(fxx, m, div(n, 2)) .+ sample(fyy, m, div(n, 2)) .+
                     sample(fzz, m, div(n, 2)))
end

"""Laplace-Beltrami operator of a SPHEREFUN (port of @spherefun/lap.m)."""
lap(f::SphereFun) = laplacian(f)

"""Biharmonic operator of a SPHEREFUN, laplacian(laplacian(f)) (port of @spherefun/biharm.m)."""
biharm(f::SphereFun) = laplacian(laplacian(f))

"""Biharmonic operator of a SPHEREFUN (port of @spherefun/biharmonic.m)."""
biharmonic(f::SphereFun) = biharm(f)

"""
    G = gradient(f::SphereFun)

Tangential gradient of a SPHEREFUN in Cartesian coordinates, a SPHEREFUNV
(port of @spherefun/gradient.m).
"""
function gradient(f::SphereFun; nargout::Int = 1)
    # Empty check.
    if isempty(f)
        return SphereFunv()
    end
    fx = diff(f, 1)   # diff in x-variable
    fy = diff(f, 2)   # diff in y-variable
    fz = diff(f, 3)   # diff in z-variable
    return spherefunv(fx, fy, fz)
end

"""Tangential gradient of a SPHEREFUN (port of @spherefun/grad.m)."""
grad(f::SphereFun; nargout::Int = 1) = gradient(f)

"""
    G = curl(f::SphereFun)

Surface curl of a scalar SPHEREFUN, the SPHEREFUNV `n x grad(f)` where n is
the unit normal (port of @spherefun/curl.m).
"""
function curl(f::SphereFun)
    # Empty check.
    if isempty(f)
        return SphereFunv()
    end
    # Gradient of f:
    F = gradient(f)
    Fc = F.components

    # Unit normal vector (x, y, z):
    x = spherefun((x, y, z) -> x, f.domain)
    y = spherefun((x, y, z) -> y, f.domain)
    z = spherefun((x, y, z) -> z, f.domain)

    # Cross product:
    gx = plus(times(uminus(z), Fc[2]), times(y, Fc[3]))
    gy = minus(times(z, Fc[1]), times(x, Fc[3]))
    gz = plus(times(uminus(y), Fc[1]), times(x, Fc[2]))

    return spherefunv(gx, gy, gz)
end

# -------------------------------------------------------------------- norm ---
"""
    normF = norm(f::SphereFun, p = 2)
    normF, normloc = norm(f, Inf; nargout = 2)

Norm of a SPHEREFUN (port of @spherefun/norm.m): `p = 2` or "fro" the
L2-norm on the sphere, `Inf`/"inf"/"max" the absolute maximum (and its
location), even integers p the Lp-norm.
"""
norm(f::SphereFun; nargout::Int = 1) = _spherefun_norm(f, 2; nargout = nargout)
norm(f::SphereFun, p::Real; nargout::Int = 1) = _spherefun_norm(f, p; nargout = nargout)
norm(f::SphereFun, p::Union{AbstractString,Symbol}; nargout::Int = 1) =
    _spherefun_norm(f, String(p); nargout = nargout)

function _spherefun_norm(f::SphereFun, p; nargout::Int = 1)
    if isempty(f)
        normF = Float64[]
        return nargout > 1 ? (normF, nothing) : normF
    end
    normloc = nothing
    if p == 1
        cheb_error("CHEBFUN:SPHEREFUN:norm:norm", "SPHEREFUN does not support L1-norm, yet")
    elseif p == 2 || p == "fro"   # Definite integral of f.^2
        # L^2-norm is sum of squares of sv.
        s = svdvals(f)
        normF = sqrt(msum(s .^ 2))
    elseif (p isa Real && p == Inf) || p == "inf" || p == "max"
        Y, X = minandmax2(f; nargout = 2)
        normF, idx = mfindmax(abs.(Y))
        normloc = X[idx, :]
    elseif (p isa Real && p == -Inf) || p == "-inf" || p == "min"
        cheb_error("CHEBFUN:SPHEREFUN:norm:norm", "SPHEREFUN does not support this norm.")
    elseif p isa Real
        if abs(mround(p) - p) < eps()
            p = Int(mround(p))
            f = power(f, p)
            if mod(p, 2) == 0
                normF = mpower(sum2(f), 1 / p)
            else
                cheb_error("CHEBFUN:SPHEREFUN:norm:norm", "p-norm must have p even for now.")
            end
        else
            cheb_error("CHEBFUN:SPHEREFUN:norm:norm", "SPHEREFUN does not support this norm.")
        end
    else
        cheb_error("CHEBFUN:SPHEREFUN:norm:unknown", "Unknown norm.")
    end
    return nargout > 1 ? (normF, normloc) : normF
end

# --------------------------------------------------------------------- svd ---
"""
    s = svd(f::SphereFun; nargout = 1)     (= svdvals(f))
    U, S, V = svd(f; nargout = 3)

Singular value decomposition of a SPHEREFUN with respect to the L2 inner
product on the sphere (port of @spherefun/svd.m): the columns are
orthogonalized with the weight sin(theta) on [0, pi] (U is a CHEBFUN on
[0, pi]), the rows with the standard inner product.
"""
function svd(f::SphereFun; nargout::Int = 3)
    # Check for empty spherefun.
    if isempty(f)
        return nargout > 1 ? (Float64[], Float64[], Float64[]) : Float64[]
    end

    # Get the low rank representation for f.
    C, D, R = cdr(f; nargout = 3)

    # Weighted QR with the inner product of the sphere:
    QwC, RwC = _spherefun_sphereQR(C)
    QwR, RwR = qr(R; nargout = 2)

    U, S, V = _sa_svd(RwC * D * transpose(RwR))
    U = mtimes(QwC, U)
    V = mtimes(QwR, V)

    if nargout > 1
        return U, S, V
    else
        return diag(S)
    end
end
svdvals(f::SphereFun) = svd(f; nargout = 1)

# Weighted QR of the columns of A on [0, pi] with the weight sin(theta).
function _spherefun_sphereQR(A::ChebFun)
    n = length(A)
    # Make the discrete analog of A slightly larger than A:
    n = n + 9
    x, w = legpts(n, [0, pi]; nargout = 2)          # Legendre points
    x = vec(x)
    w = vec(w)
    # Weights (sqrt of the Legendre weights times sin(theta)):
    WR = Diagonal(sqrt.(w .* sin.(x)))
    invWR = Diagonal(1 ./ sqrt.(w .* sin.(x)))
    discreteQ, discreteR = _spherefun_qrecon(WR * _sa_asmat(feval_mat(A, x)))
    # Enforce diag(R) >= 0:
    s = sign.(diag(discreteR))
    s[s .== 0] .= 1
    S = Diagonal(s)
    discreteQ = invWR * discreteQ * S
    discreteR = S * discreteR
    # Make a CHEBFUN on [0, pi] (from values at Legendre points):
    Q = chebfun(legvals2chebvals(discreteQ), [0.0, pi])
    R = Matrix(discreteR)
    return Q, R
end

# MATLAB [Q, R] = qr(A, 0) (economy size).
function _spherefun_qrecon(A::AbstractMatrix)
    F = qr(Matrix(A))
    k = min(size(A)...)
    Q = Matrix(F.Q)[:, 1:k]
    R = Matrix(F.R)[1:k, :]
    return Q, R
end

"""
    s = BMCsvd(f)
    U, S, V = BMCsvd(f; nargout = 3)

Singular values of a SPHEREFUN in the doubled-up coordinates, computed
separately for the plus and minus parts (port of @spherefun/BMCsvd.m).
"""
function BMCsvd(f::SphereFun; nargout::Int = 1)
    # Get the low rank representation for f.
    C, D, R = cdr(f; nargout = 3)

    # Extract information:
    dom = f.domain
    width = dom[2] - dom[1]
    height = dom[4] - dom[3]

    # If the function is the zero function then special care is required.
    if mnorm(D) == 0
        if nargout > 1
            f = spherefun((x, y, z) -> 1.0, dom)
            U = mtimes(1 / sqrt(width), simplify(f.cols))
            V = mtimes(1 / sqrt(height), simplify(f.rows))
            return U, 0, V
        else
            return 0
        end
    end

    if !isempty(f.idxPlus)
        Cplus = extractColumns(C, f.idxPlus)
        Rplus = extractColumns(R, f.idxPlus)
        Dplus = D[f.idxPlus, f.idxPlus]
        Uplus, Splus, Vplus = _spherefun_svdCDR(Cplus, Dplus, Rplus)
    else
        Uplus = nothing
        Splus = zeros(0, 0)
        Vplus = nothing
    end

    if !isempty(f.idxMinus)
        Cminus = extractColumns(C, f.idxMinus)
        Rminus = extractColumns(R, f.idxMinus)
        Dminus = D[f.idxMinus, f.idxMinus]
        Uminus, Sminus, Vminus = _spherefun_svdCDR(Cminus, Dminus, Rminus)
    else
        Uminus = nothing
        Sminus = zeros(0, 0)
        Vminus = nothing
    end

    s = [diag(Splus); diag(Sminus)]
    id = sortperm(s; rev = true, alg = MergeSort)
    s = s[id]
    if nargout <= 1
        return s
    end
    U = extractColumns(_spherefun_hcatq(Uplus, Uminus), id)
    S = _sa_diagm(s)
    V = extractColumns(_spherefun_hcatq(Vplus, Vminus), id)
    return U, S, V
end

_spherefun_hcatq(a::Nothing, b) = b
_spherefun_hcatq(a, b::Nothing) = a
_spherefun_hcatq(a, b) = horzcat(a, b)

function _spherefun_svdCDR(C, D, R)
    Qleft, Rleft = qr(C; nargout = 2)
    Qright, Rright = qr(R; nargout = 2)
    U, S, V = _sa_svd(Rleft * D * transpose(Rright))
    U = mtimes(Qleft, U)
    V = mtimes(Qright, V)
    return U, S, V
end

# --------------------------------------------------------------- minandmax2 --
"""
    Y = minandmax2(f::SphereFun)
    Y, X = minandmax2(f; nargout = 2)

Global minimum and maximum of a SPHEREFUN (port of @spherefun/minandmax2.m):
`Y = [min, max]`, `X` the 2 x 2 matrix of their locations (lambda, theta).
The doubled-up function is converted to a CHEBFUN2 (`C*D*R.'`), an initial
guess is taken from the tensor grid and refined by an optimization
algorithm (MATLAB tries FMINCON first; this port uses its FMINSEARCH
fallback, see `_sa_fminsearch`).
"""
function minandmax2(f::SphereFun; nargout::Int = 1)
    # Empty check:
    if isempty(f)
        return nargout > 1 ? (Float64[], Float64[]) : Float64[]
    end

    # Convert to a chebfun2 object in the doubled-up coordinates.
    C, D, R = cdr(f; nargout = 3)
    f = mtimes(mtimes(C, D), transpose(R))

    # Maximum possible sample matrix size:
    maxsize = 4e3

    # Is the function the zero function?
    if iszero(f)
        dom = f.domain
        X = [(dom[2] + dom[1]) / 2 (dom[4] + dom[3]) / 2]
        X = [X; X]
        Y = [0.0, 0.0]
        return nargout > 1 ? (Y, X) : Y
    end

    frows = f.rows
    fcols = f.cols
    piv = f.pivotValues
    dom = f.domain

    # Share out scaling:
    sgn = permutedims(sign.(piv))
    sq = 1 ./ sqrt.(abs.(piv))
    frows = mtimes(frows, _sa_diagm(vec(permutedims(sq) .* sgn)))
    fcols = mtimes(fcols, _sa_diagm(sq))

    Y = zeros(2)
    X = zeros(2, 2)
    if length(f) == 1 # Rank-1 is easy:
        # We can find it from taking maximum and minimum in x and y direction.
        yr, xr = minandmax(frows)
        yc, xc = minandmax(fcols)
        yr = vec(yr)
        xr = vec(xr)
        yc = vec(yc)
        xc = vec(xc)
        # All possible combinations:
        vv = [yr[1] * yc[1], yr[1] * yc[2], yr[2] * yc[1], yr[2] * yc[2]]
        Y[2], indmx = mfindmax(vv)
        Y[1], indmn = mfindmin(vv)

        # Work out the location of the maximum.
        X[1, 1] = xr[2]
        X[1, 2] = xc[2]
        if indmn <= 2
            X[1, 1] = xr[1]
        end
        if mod(indmn, 2) == 1
            X[1, 2] = xc[1]
        end
        X[2, 1] = xr[2]
        X[2, 2] = xc[2]
        if indmx <= 2
            X[2, 1] = xr[1]
        end
        if mod(indmx, 2) == 1
            X[2, 2] = xc[1]
        end
    elseif length(f) <= maxsize
        # We seek a fast initial guess.
        ypts = [trigpts(length(fcols), fcols.domain); pi]
        xpts = [trigpts(length(frows), frows.domain); pi]
        cvals = feval_mat(fcols, ypts)
        rvals = feval_mat(frows, xpts)
        A = cvals * transpose(rvals)

        # Minimum entry in discretisation.
        _, ind = mfindmin(vec(A))
        row, col = _chebfun2_myind2sub(size(A), ind)
        X[1, 1] = xpts[col]
        X[1, 2] = ypts[row]
        Y[1] = feval(f, X[1, 1], X[1, 2])

        # Maximum entry in discretisation.
        _, ind = mfindmax(vec(A))
        row, col = _chebfun2_myind2sub(size(A), ind)
        X[2, 1] = xpts[col]
        X[2, 2] = ypts[row]
        Y[2] = feval(f, X[2, 1], X[2, 2])

        # Get more digits with optimisation algorithms.
        # (MATLAB first tries FMINCON from the Optimization Toolbox; this port
        # uses its fallback: convert to an unconstrained problem and use
        # FMINSEARCH.)
        try
            # Maps from [-1, 1] to [dom(1:2)] and [dom(3:4)], respectively.
            map1 = createMap(BndFun, dom[1:2])
            map2 = createMap(BndFun, dom[3:4])
            # Unconstrained initial guesses:
            Z = zeros(2, 2)
            Z[:, 1] = masin.(map1.Inv.(X[:, 1]))
            Z[:, 2] = masin.(map2.Inv.(X[:, 2]))
            m1 = x -> map1.For(sin(x))
            m2 = x -> map2.For(sin(x))
            ff = f
            f_mapped = x -> feval(ff, m1(x[1]), m2(x[2]))
            mn, Y1 = _sa_fminsearch(x -> real(f_mapped(x)), Z[1, :], eps(), eps())
            mx, Y2 = _sa_fminsearch(x -> -real(f_mapped(x)), Z[2, :], eps(), eps())
            Y[1] = Y1
            Y[2] = -Y2
            X[1:2, 1] = m1.([mn[1], mx[1]])
            X[1:2, 2] = m2.([mn[2], mx[2]])
        catch err
            err isa InterruptException && rethrow()
            # Nothing is going to work so initial guesses will have to do.
        end
    else
        cheb_error("CHEBFUN:SPHEREFUN:minandmax2:length", "Rank is too large.")
    end

    # Map the locations from the doubled-up sphere back to the sphere.
    if X[1, 1] < 0
        X[1, 1] = X[1, 1] + pi
        X[1, 2] = -X[1, 2]
    end
    if X[2, 1] < 0
        X[2, 1] = X[2, 1] + pi
        X[2, 2] = -X[2, 2]
    end
    return nargout > 1 ? (Y, X) : Y
end
