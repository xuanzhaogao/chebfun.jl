# Ports of the linear algebra, optimization and geometric methods of @diskfun:
# svd, BMCsvd, norm, lu, chol, minandmax2, max2, min2, roots, restrict,
# rotate, circshift, flipxy, fliplr, flipud, flipdim, vertcat.

# -------------------------------------------------------------------- svd ----
"""
    s = svdvals(f::DiskFun)
    U, S, V = svd(f::DiskFun)

Singular value decomposition of a DISKFUN (port of @diskfun/svd.m).  V is a
quasimatrix of orthogonal CHEBFUN objects, U is a quasimatrix of CHEBFUN
objects on [0, 1] that are orthogonal with respect to the r weight (derived
from the measure on the disk) and S is a diagonal matrix with the singular
values on the diagonal.  The number of singular values returned is equal to
the rank of the DISKFUN.
"""
function svd(f::DiskFun; nargout::Int = 3)
    if isempty(f)
        return Float64[]
    end

    # Get CDR decomposition of f:
    C, D, R = cdr(f; nargout = 3)
    C = restrict(C, [0, 1])

    # Do QR in both variables, one with the weighted inner-product and one
    # with the standard L2 inner-product.
    QwC, RwC = _diskfun_diskQR(C)
    QwR, RwR = qr(R; nargout = 2)

    # Use the QR factorizations of the columns and rows to make up the SVD of
    # the DISKFUN object.  Since
    #
    #        C * D * R' = QwC * ( RwC * D * RwR' ) * QwR'
    #
    # we compute the SVD of ( RwC * D * RwR' ).
    U, S, V = _sa_svd(RwC * D * transpose(_diskfun_tomat(RwR)))
    U = mtimes(QwC, U)
    V = mtimes(QwR, V)

    # Output just like the svd of a matrix.
    if nargout > 1
        return U, S, V
    else
        return diag(S)
    end
end
svdvals(f::DiskFun) = svd(f; nargout = 1)

# Fast version of the abstractQR code, specifically for the disk.
function _diskfun_diskQR(A::ChebFun)
    n = length(A) + 1           # Can probably get away with a smaller n.
    r, w = legpts(n, [0, 1]; nargout = 2)    # Legpts
    r = vec(r)
    w = vec(w)

    # Do a weighted QR, and then unweight the QR:
    wr = sqrt.(w .* r)

    # Discrete QR with inner product <u,v> = sum(r*conj(u).*v):
    F = qr(wr .* feval_mat(A, r))
    discreteQ = Matrix(F.Q)
    discreteR = Matrix(F.R)

    s = sign.(diag(discreteR))    # }
    s[s .== 0] .= 1               # } Enforce diag(R) >= 0

    # Undo the weighting:
    discreteQ = ((1 ./ wr) .* discreteQ) .* transpose(s)
    # Correct the signs in R:
    discreteR = s .* discreteR

    # Go back to continuous land:
    Q = chebfun(legvals2chebvals(discreteQ), [0, 1])
    return Q, discreteR
end

"""
    s = BMCsvd(f::DiskFun)
    U, S, V = BMCsvd(f; nargout = 3)

Unweighted singular value decomposition of a DISKFUN on [-pi, pi] x [-1, 1]
(port of @diskfun/BMCsvd.m): the SVD of the diskfun as if it lives on the
domain [-pi,pi]x[-1,1] with respect to the L2 inner product, computed
separately for the plus and minus parts and then sorted.
"""
function BMCsvd(f::DiskFun; nargout::Int = 1)
    C, D, R = cdr(f; nargout = 3)

    # If the function is the zero function then special care is required.
    if mnorm(D) == 0
        if nargout > 1
            # (The MATLAB code refers to undefined variables here.)
            cheb_error("CHEBFUN:DISKFUN:BMCsvd:zero",
                       "BMCsvd with three outputs is not defined for the zero function.")
        else
            return 0.0
        end
    end

    # Split into the plus/minus decomposition and do SVD on each piece.
    if !isempty(f.idxPlus)
        Cplus = _diskfun_cols(C, f.idxPlus)
        Rplus = _diskfun_cols(R, f.idxPlus)
        Dplus = D[f.idxPlus, f.idxPlus]
        Uplus, Splus, Vplus = _diskfun_svdCDR(Cplus, Dplus, Rplus)
        splus = diag(Splus)
    else
        Uplus = ChebFun()
        splus = Float64[]
        Vplus = ChebFun()
    end

    if !isempty(f.idxMinus)
        Cminus = _diskfun_cols(C, f.idxMinus)
        Rminus = _diskfun_cols(R, f.idxMinus)
        Dminus = D[f.idxMinus, f.idxMinus]
        Uminus, Sminus, Vminus = _diskfun_svdCDR(Cminus, Dminus, Rminus)
        sminus = diag(Sminus)
    else
        Uminus = ChebFun()
        sminus = Float64[]
        Vminus = ChebFun()
    end

    # Combine the two and sort the results.

    # TODO: Allow for the user to request the plus/minus decomposition.
    s = vcat(splus, sminus)
    id = msortperm(s; rev = true)
    s = s[id]

    if nargout <= 1
        return s
    end
    U = _diskfun_cols(_diskfun_hcat(Uplus, Uminus), id)
    S = Matrix(Diagonal(s))
    V = _diskfun_cols(_diskfun_hcat(Vplus, Vminus), id)
    return U, S, V
end

# Standard skinny QR algorithm for computing SVD:
#   f = C D R'                 (cdr decomposition)
#   C = Q_C R_C                (qr decomposition)
#   R = Q_R R_R                (qr decomposition)
#   f = Q_C (R_C D R_R') Q_R'
#   R_C D R_R' = U S V'        (svd)
function _diskfun_svdCDR(C, D, R)
    Qleft, Rleft = qr(C; nargout = 2)
    Qright, Rright = qr(R; nargout = 2)
    U, S, V = _sa_svd(_diskfun_tomat(Rleft) * D * transpose(_diskfun_tomat(Rright)))
    U = mtimes(Qleft, U)
    V = mtimes(Qright, V)
    return U, S, V
end

# -------------------------------------------------------------------- norm ---
"""
    norm(f::DiskFun)            sqrt(integral of abs(f)^2) (= norm(f, 2), norm(f, "fro"))
    norm(f::DiskFun, Inf)       global maximum in absolute value (also "inf", "max")
    normF, normloc = norm(f, Inf; nargout = 2)
    norm(f::DiskFun, p)         p even: (sum2(f.^p))^(1/p)

Norm of a DISKFUN (port of @diskfun/norm.m).  The 1-norm and the minimum
"norm" are not implemented.
"""
norm(f::DiskFun; nargout::Int = 1) = _diskfun_norm(f, 2; nargout = nargout)
norm(f::DiskFun, p::Real; nargout::Int = 1) = _diskfun_norm(f, p; nargout = nargout)
norm(f::DiskFun, p::Union{AbstractString,Symbol}; nargout::Int = 1) =
    _diskfun_norm(f, String(p); nargout = nargout)

function _diskfun_norm(f::DiskFun, p; nargout::Int = 1)
    normloc = nothing
    if isempty(f)
        # Empty diskfun has norm empty.
        normF = Float64[]
    elseif p isa Real && p == 1
        cheb_error("CHEBFUN:DISKFUN:norm:norm", "DISKFUN does not support L1-norm.")
    elseif (p isa Real && p == 2) || p == "fro"   # Definite integral of f.^2.
        s = svdvals(f)
        normF = sqrt(msum(s .^ 2))
    elseif (p isa Real && p == Inf) || p == "inf" || p == "max"
        Y, X = minandmax2(f; nargout = 2)
        normF, idx = mfindmax(abs.(Y))
        normloc = X[idx, :]
    elseif (p isa Real && p == -Inf) || p == "-inf" || p == "min"
        cheb_error("CHEBFUN:DISKFUN:norm:norm", "DISKFUN does not support this norm.")
    elseif p isa Real
        if abs(mround(p) - p) < eps()
            p = mround(Int, p)
            f = power(f, p)
            if mod(p, 2) == 0
                normF = mpower(sum2(f), 1 / p)
            else
                cheb_error("CHEBFUN:DISKFUN:norm:norm", "p-norm must have p even for now.")
            end
        else
            cheb_error("CHEBFUN:DISKFUN:norm:norm", "DISKFUN does not support this norm.")
        end
    else
        cheb_error("CHEBFUN:DISKFUN:norm:unknown", "Unknown norm.")
    end
    return nargout > 1 ? (normF, normloc) : normF
end

# ------------------------------------------------------------------ lu/chol --
"""
    lu(f::DiskFun)

LU factorization of a DISKFUN is not supported: an error (port of
@diskfun/lu.m).
"""
lu(f::DiskFun, varargin...; nargout::Int = 2) =
    cheb_error("CHEBFUN:DISKFUN:LU:notSupported",
               "LU factorization of a DISKFUN is not supported.")

"""
    R = chol(f::DiskFun)
    L = chol(f::DiskFun, "lower")
    R, p = chol(f; nargout = 2)

Cholesky factorization of a DISKFUN (port of @diskfun/chol.m): the
factorization of F(theta, r) on [-pi, pi] x [-1, 1] (the CDR decomposition
as a CHEBFUN2), see SEPARABLEAPPROX chol.
"""
function chol(f::DiskFun, varargin...; nargout::Int = 1)
    # Requires evaluations of f in polar coords once passed to
    # separableApprox, so we make a chebfun2:
    f = cart2pol(f, "cdr")
    return chol(f, varargin...; nargout = nargout)
end

# -------------------------------------------------------------- minandmax2 ---
"""
    Y = minandmax2(f::DiskFun)
    Y, X = minandmax2(f::DiskFun; nargout = 2)

Global minimum and maximum of a DISKFUN (port of @diskfun/minandmax2.m):
`Y = [min, max]`, and `X` the 2 x 2 matrix of their positions in polar
coordinates (`f(X[1,1], X[1,2], "polar") = Y[1]`, `f(X[2,1], X[2,2],
"polar") = Y[2]`).

For rank > 1 the initial guesses from a Fourier-Chebyshev grid are refined
by an optimization algorithm.  MATLAB first tries FMINCON (Optimization
Toolbox) and falls back to FMINSEARCH; this port uses the FMINSEARCH path
(the Nelder-Mead implementation `_sa_fminsearch`).
"""
function minandmax2(f::DiskFun; nargout::Int = 1)
    # check for empty DISKFUN.
    if isempty(f)
        return nargout > 1 ? (Float64[], Float64[]) : Float64[]
    end

    f = cart2pol(f, "cdr")
    # Maximum possible sample matrix size:
    maxsize = 4000

    # Is the function the zero function?
    if iszero(f)
        dom = f.domain
        X = [(dom[2] + dom[1]) / 2 (dom[4] + dom[3]) / 2]
        X = [X; X]
        Y = [0.0, 0.0]
        return nargout > 1 ? (Y, X) : Y
    end

    # Extract low rank representation:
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

        # Find minandmax of rows and columns:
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
        # We seek a fast initial guess. So we first truncate the DISKFUN.
        ypts = chebpts(length(fcols), fcols.domain)
        xpts = vcat(trigpts(length(frows), frows.domain), pi)
        cvals = feval_mat(fcols, ypts)
        rvals = feval_mat(frows, xpts)

        A = cvals * transpose(rvals)
        # Maximum entry in discretisation.
        _, ind = mfindmin(vec(A))
        row, col = _diskfun_myind2sub(size(A), ind)
        X[1, 1] = xpts[col]
        X[1, 2] = ypts[row]
        Y[1] = real(feval(f, X[1, 1], X[1, 2]))
        # Minimum entry in discretisation.
        _, ind = mfindmax(vec(A))
        row, col = _diskfun_myind2sub(size(A), ind)
        X[2, 1] = xpts[col]
        X[2, 2] = ypts[row]
        Y[2] = real(feval(f, X[2, 1], X[2, 2]))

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
            # Maps from R to [dom(1), dom(2)] and [dom(3), dom(4)], respectively.
            m1 = x -> map1.For(sin(x))
            m2 = x -> map2.For(sin(x))
            # Set options: (TolFun = TolX = eps)
            f_mapped = x -> feval(f, m1(x[1]), m2(x[2]))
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
        cheb_error("CHEBFUN:DISKFUN:minandmax2:length", "Rank is too large.")
    end

    # If the location of the max/min is outside of [0,1]x[-pi,pi], which can
    # happen because Diskfun is based on the double Fourier sphere method,
    # then translate back to [0,1]x[-pi,pi] using BMC symmetry:

    # check minimum:
    if X[1, 1] < 0
        X[1, 1] = X[1, 1] + 1
        X[1, 2] = -X[1, 2]
    end

    # check maximum:
    if X[2, 1] < 0
        X[2, 1] = X[2, 1] + 1
        X[2, 2] = -X[2, 2]
    end

    return nargout > 1 ? (Y, X) : Y
end

"""
    M = max2(f::DiskFun)
    M, loc = max2(f::DiskFun; nargout = 2)

Global maximum of a DISKFUN and its location in Cartesian coordinates (port
of @diskfun/max2.m).
"""
function max2(f::DiskFun; nargout::Int = 1)
    if isempty(f)
        return nothing
    end
    # Give CDR to separableApprox so it evaluates in polar.
    f = cart2pol(f, "cdr")
    if nargout <= 1
        return max2(f)
    end
    # Return loc in Cartesian coords.
    val, loc = max2(f; nargout = 2)
    loc = collect(loc)
    t = loc[1]
    loc[1] = loc[2] * cos(t)
    loc[2] = loc[2] * sin(t)
    return val, loc
end

"""
    M = min2(f::DiskFun)
    M, loc = min2(f::DiskFun; nargout = 2)

Global minimum of a DISKFUN and its location in Cartesian coordinates (port
of @diskfun/min2.m).
"""
function min2(f::DiskFun; nargout::Int = 1)
    if isempty(f)
        return nothing
    end
    # Give cdr to separableApprox.
    f = cart2pol(f, "cdr")
    if nargout <= 1
        return min2(f)
    end
    # Return loc in Cartesian coords.
    val, loc = min2(f; nargout = 2)
    loc = collect(loc)
    t = loc[1]
    loc[1] = loc[2] * cos(t)
    loc[2] = loc[2] * sin(t)
    return val, loc
end

# ------------------------------------------------------------------- roots ---
"""
    r = roots(f::DiskFun)
    r = roots(f::DiskFun, g::DiskFun)

Zero contours of a DISKFUN (port of @diskfun/roots.m): `roots(f)` returns
the zero contours of F as a CHEBFUN with one complex-valued column
x + i*y per contour (found from F(theta, r) in polar coordinates, see
SEPARABLEAPPROX roots).  `roots(f, g)` returns the isolated common zeros of
F and G as a k x 2 matrix of Cartesian coordinates [x y].
"""
function roots(f::DiskFun, g = nothing, varargin...; nargout::Int = 1)
    # Check for empty:
    if isempty(f)
        return Float64[]
    end

    # convert f to a polar chebfun2
    f = cart2pol(f)

    # check for a second diskfun
    if g isa DiskFun
        dom = [-pi, pi, 0, 1]
        # we require f and g to be chebfuns. Cart2pol isn't enough because
        # it keeps the rows represented in the Fourier basis.
        f0 = f
        g0 = g
        f = chebfun2(VecOp((t, r) -> feval(f0, t, r)), dom)
        g = chebfun2(VecOp((t, r) -> feval(g0, t, r, "polar")), dom)
        r = roots(f, g, varargin...)

        # convert to cartesian
        if !isempty(r)
            x = r[:, 2] .* cos.(r[:, 1])
            y = r[:, 2] .* sin.(r[:, 1])
            r = hcat(x, y)
        end
        return r
    end

    rts = g === nothing ? roots(f) : roots(f, g, varargin...)

    # convert from polar coords to complex-valued chebfuns:
    isempty(rts) && return rts
    x = chebpts(max(length(rts), 101))

    r = feval_mat(rts, x)
    rvals = imag(r) .* exp.(1im .* real(r)) # c = re^(i*x)

    return chebfun(rvals)
end

# ---------------------------------------------------------------- restrict ---
"""
    restrict(f::DiskFun, dom)

The domain of a diskfun cannot be restricted: an error (port of
@diskfun/restrict.m).
"""
restrict(f::DiskFun, dom) =
    cheb_error("CHEBFUN:DISKFUN:RESTRICT:fail", "The domain of a diskfun cannot be restricted.")

# -------------------------------------------------- rotations and flips ------
"""
    f = circshift(h::DiskFun, alpha)

Circular (periodic) shift of a diskfun by alpha units in the angular
(polar) direction, i.e. a rotation by the angle alpha (counterclockwise for
positive alpha) (port of @diskfun/circshift.m).
"""
function Base.circshift(h::DiskFun, alpha::Number)
    # This is what we want to do.  However, we can do it much master by
    # drilling down to the trigtechs representing the rows:
    # h = diskfun(@(t, r) feval(h, t-alpha, r, 'polar'), 'polar');
    f = copy(h)
    # Operate at the trigtech level to make things fast
    rtechs = circshift(f.rows.funs[1].onefun, alpha / pi)
    f.rows = _diskfun_setonefun(f.rows, rtechs)
    # Weird feval behavior in CHEBFUN requires this:
    f.rows.pointValues = feval(rtechs, [-1.0, 1.0])
    return f
end
Base.circshift(h::DiskFun) = h

"""
    f = rotate(h::DiskFun, alpha = 0)

Rotate a DISKFUN by the angle alpha (radians); positive alpha rotates
counterclockwise (port of @diskfun/rotate.m, which calls CIRCSHIFT).
"""
rotate(h::DiskFun, alpha = 0) = circshift(h, alpha)

"""
    g = flipxy(f::DiskFun)

Returns the diskfun G(Y, X) given F(X, Y) (port of @diskfun/flipxy.m).
"""
function flipxy(f::DiskFun)
    if isempty(f)
        return diskfun()
    end
    g = rotate(f, -pi / 4)
    g = copy(g)
    g.rows = flipud(g.rows)
    return rotate(g, pi / 4)
end

"""
    f = fliplr(g::DiskFun)

Flip/reverse a DISKFUN over the y-axis: f(x, y) = g(-x, y) (port of
@diskfun/fliplr.m).
"""
function fliplr(g::DiskFun)
    if isempty(g)
        return g
    end
    f = copy(g)
    f.cols = flipud(g.cols)
    f.rows = flipud(g.rows)
    return f
end

"""
    f = flipud(g::DiskFun)

Flip/reverse a DISKFUN over the x-axis: f(x, y) = g(x, -y) (port of
@diskfun/flipud.m).
"""
function flipud(g::DiskFun)
    if isempty(g)
        return diskfun()
    end
    f = copy(g)
    f.rows = flipud(g.rows)
    return f
end

"""
    f = flipdim(g::DiskFun, dim)

Flip/reverse a DISKFUN: dim = 1 gives flipud(g), dim = 2 fliplr(g) (port of
@diskfun/flipdim.m).
"""
function flipdim(g::DiskFun, dim)
    # Empty check:
    if isempty(g)
        return g
    end
    # Use the code in flipud and fliplr.
    if dim == 1
        return flipud(g)
    elseif dim == 2
        return fliplr(g)
    else
        cheb_error("CHEBFUN:DISKFUN:flipdim:badDim2", "Dimension not recognised.")
    end
end

# ----------------------------------------------------------------- vertcat ---
"""
    F = vertcat(f, g)  /  [f; g]

Vertical concatenation of two DISKFUN objects: a DISKFUNV (port of
@diskfun/vertcat.m).  `vertcat(f)` returns f.
"""
function vertcat(f1::DiskFun, rest::Union{SeparableApprox,ChebFun2v,Number}...)
    if isempty(rest)
        # VERTCAT of one argument just returns the same thing back to the user:
        return f1
    elseif length(rest) == 1
        if rest[1] isa DiskFun
            return diskfunv(f1, rest[1])
        else
            cheb_error("DISKFUN:vertcat:tooManyComponents",
                       "Only DISKFUN objects are valid to concatenate.")
        end
    else
        cheb_error("DISKFUN:vertcat:tooManyInputs",
                   "Can only vertically concatenate two DISKFUN objects.")
    end
end
Base.vcat(f::DiskFun, rest::Union{SeparableApprox,ChebFun2v,Number}...) = vertcat(f, rest...)
