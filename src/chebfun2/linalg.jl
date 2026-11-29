# Ports of the linear algebra, norm, restriction and optimization methods of
# @separableApprox: svd, qr, lu, chol, rank, norm, restrict, fliplr, flipud,
# flipdim, squeeze, max, min, max2, min2, minandmax2, minandmax2est.

# -------------------------------------------------------------------- svd ----
"""
    U, S, V = svd(f; nargout = 3)
    s = svd(f; nargout = 1)        (= svdvals(f))

Singular value decomposition of a SEPARABLEAPPROX (port of
@separableApprox/svd.m).  U and V are CHEBFUNs with orthonormal columns and
S a diagonal matrix, f = U * S * V'.  The number of singular values is the
rank (length) of f.
"""
function svd(f::SeparableApprox; nargout::Int = 3)
    # Empty check:
    if isempty(f)
        return nargout > 1 ? (ChebFun(), Float64[], ChebFun()) : Float64[]
    end
    # Get the low rank representation for f.
    cols, D, rows = cdr(f; nargout = 3)
    d = diag(D)

    # Extract information:
    dom = f.domain
    width = dom[2] - dom[1]
    height = dom[4] - dom[3]

    # If the function is the zero function then special care is required.
    if norm(d) == 0
        if nargout > 1
            f = plus(1, mtimes(0, f))
            U = mtimes(1 / sqrt(width), simplify(f.cols, nothing, "globaltol"))
            V = mtimes(1 / sqrt(height), simplify(f.rows, nothing, "globaltol"))
            return U, fill(0.0, 1, 1), V
        else
            return [0.0]
        end
    else
        # If the function is non-zero then do the standard stuff.
        #
        # Algorithm:
        #   f = C D R'                 (cdr decomposition)
        #   C = Q_C R_C                (qr decomposition)
        #   R = Q_R R_R                (qr decomposition)
        #   f = Q_C (R_C D R_R') Q_R'
        #   R_C D R_R' = U S V'        (svd)
        Qleft, Rleft = qr(cols; nargout = 2)
        Qright, Rright = qr(rows; nargout = 2)
        U, S, V = _sa_svd(Rleft * D * transpose(Rright))
        U = mtimes(Qleft, U)
        V = mtimes(Qright, V)
        # Output just like the svd of a matrix.
        if nargout > 1
            return U, S, V
        else
            return diag(S)
        end
    end
end

"""
    s = svdvals(f)

Singular values of a SEPARABLEAPPROX (MATLAB `s = svd(f)`).
"""
svdvals(f::SeparableApprox) = svd(f; nargout = 1)

"""
    r = rank(f)
    r = rank(f, tol)

Rank of a SEPARABLEAPPROX: the number of singular values above TOL times
the largest one (port of @separableApprox/rank.m).
"""
function rank(f::SeparableApprox, tol = 0)
    # Empty check:
    isempty(f) && return 0
    # Compute the singular values of f.
    s = svdvals(f)
    # Check for zero function.
    if maximum(s) == 0
        return 0
    else
        # r = no. of s.v. above relative tol.
        return findlast(s ./ s[1] .> tol)
    end
end

# --------------------------------------------------------------------- qr ----
"""
    Q = qr(f)
    Q, R = qr(f; nargout = 2)
    Q, R, E = qr(f; nargout = 3)

Orthogonal-triangular decomposition of a SEPARABLEAPPROX (port of
@separableApprox/qr.m): F = Q * R with Q a unitary column quasimatrix and R
an upper-triangular row quasimatrix; E holds the x-locations of the pivots.
"""
function qr(f::SeparableApprox, ignored = nothing; nargout::Int = 1)
    # Empty check:
    if isempty(f)
        return nargout <= 1 ? nothing : ntuple(_ -> nothing, nargout)
    end
    # As always start with the CDR decomposition:
    C, D, R = cdr(f; nargout = 3)
    # Balance out the scaling, becareful about signs:
    sgns = sign.(diag(D))
    C = mtimes(mtimes(C, _sa_diagm(sgns)), sqrt.(abs.(D)))   # Put the signs into Q
    R = mtimes(R, sqrt.(abs.(D)))
    # QR of the column
    Q, RC = qr(C; nargout = 2)
    # Form R:
    R = mtimes(RC, transpose(R))   # still an upper-triangular quasimatrix! :)
    # Output to user:
    if nargout <= 1
        return Q
    elseif nargout == 2
        return Q, R
    else
        E = f.pivotLocations   # complete pivot Locations from GE.
        return Q, R, E[:, 1]   # Only pass the ones in x.
    end
end

# --------------------------------------------------------------------- lu ----
"""
    L = lu(f)
    L, U = lu(f; nargout = 2)
    L, U, P = lu(f; nargout = 3)
    L, U, P, Q = lu(f; nargout = 4)
    ... = lu(f, thresh; ...)

LU factorization of a SEPARABLEAPPROX (port of @separableApprox/lu.m),
computed by the continuous analogue of GE with complete pivoting.  L (inf by
k) is unit lower triangular, U (k by inf) upper triangular; P holds the
pivot locations (k x 2), or P and Q the x- and y-values of the pivots.
THRESH removes the tail of pivots below THRESH.
"""
function lu(f::SeparableApprox, thresh = 0; nargout::Int = 2)
    # Empty check:
    if isempty(f)
        return nargout <= 1 ? nothing : ntuple(_ -> nothing, nargout)
    end
    # Get the CDR factorization
    C, D, R = cdr(f; nargout = 3)
    # Pivot locations
    PivLoc = f.pivotLocations
    # Pivot sizes
    PivSize = f.pivotValues
    # rank of f.
    k = length(f)
    # Make C unit lower triangular
    Scl = diag(_sa_asmat(feval(C, PivLoc[:, 2])))
    C = mtimes(C, _sa_diagm(1 ./ Scl))
    R = mtimes(R, _sa_diagm(Scl) * D)
    L = C
    U = R
    # chop the LU:
    if thresh > 0
        newk = findfirst(abs.(PivSize) .< thresh)
        newk === nothing && (newk = 0)  # (MATLAB: an empty index)
        L = L[:, 1:newk]
        U = U[:, 1:newk]
    end
    # Convert to row quasimatrix:
    U = transpose(U)
    # Output to the user:
    if nargout < 2
        return L
    elseif nargout == 2
        return L, U
    elseif nargout == 3
        return L, U, PivLoc
    else
        return L, U, PivLoc[:, 1], PivLoc[:, 2]
    end
end

# ------------------------------------------------------------------- chol ----
"""
    R = chol(f)
    L = chol(f, "lower")
    R, p = chol(f; nargout = 2)
    L, p = chol(f, "lower"; nargout = 2)

Cholesky factorization of a nonnegative definite SEPARABLEAPPROX (port of
@separableApprox/chol.m): F = R'*R (R an upper triangular row quasimatrix)
or F = L*L'.  With two outputs no error is thrown and p is the number of
nonnegative definite terms.
"""
function chol(f::SeparableApprox, varargin...; nargout::Int = 1)
    # Empty check:
    if isempty(f)
        return nargout <= 1 ? nothing : ntuple(_ -> nothing, nargout)
    end
    # Is the separableApprox on a square domain?:
    if !domainCheck(f.cols, f.rows)
        cheb_error("CHEBFUN:SEPARABLEAPPROX:chol:domain", "SEPARABLEAPPROX is not on a square domain.")
    end
    # Get rank of f:
    k = length(f)
    # All the pivots should be on the y = x line.
    PivLoc = f.pivotLocations
    if isempty(PivLoc)
        # For some reason (probably because f was made with sampling data,
        # rather than a handle) f didn't have any pivot information. Make it
        # now:
        f = compose(f, +, 0)
        return chol(f)
    end
    # Find the first pivot location is off-diagonal:
    Diagk = findfirst(PivLoc[:, 1] .!= PivLoc[:, 2])
    Diagk !== nothing && (k = min(k, Diagk))
    # Check that the pivots are positive:
    Posk = findfirst(pivots(f) .< 0)
    Posk !== nothing && (k = min(k, Posk))
    # Were all the pivots nonnegative and the locations on the diagonal?
    posdef = (k == length(f))
    # Return an error if the function is not nonnegative definite:
    if nargout < 2 && !posdef
        cheb_error("CHEBFUN:SEPARABLEAPPROX:chol:definite",
                   "SEPARABLEAPPROX is not nonnegative definite.")
    end
    # Get the CDR decomposition (already computed by constructor):
    C, D, R = cdr(f; nargout = 3)
    # Return an error if the function is not symmetric:
    dom = f.domain
    r = 0.0192475   # arbitrary point in [-1,1]
    s = -0.34756987  # arbitrary point in [-1,1]
    r = (dom[2] - dom[1]) / 2 * r + (dom[1] + dom[2]) / 2
    s = (dom[4] - dom[3]) / 2 * s + (dom[3] + dom[4]) / 2
    symTest = abs(feval(f, r, s) - feval(f, s, r)) < 1e2 * eps()
    if !symTest
        cheb_error("CHEBFUN:SEPARABLEAPPROX:chol:symmetric",
                   "The SEPARABLEAPPROX must be a symmetric function.")
    end
    # How many terms are posdef:
    p = k
    # Extract out posdef part:
    C = C[:, 1:p]
    D = D[1:p, 1:p]
    R = R[:, 1:p]
    # Balance scaling:
    C = mtimes(C, msqrt.(D))
    R = mtimes(R, msqrt.(D))
    # Output to user:
    lower = length(varargin) > 0 && _sa_streq(varargin[1], "lower")
    if nargout < 2
        return lower ? C : transpose(R)
    else
        return lower ? (C, p) : (transpose(R), p)
    end
end

# ------------------------------------------------------------------- norm ----
"""
    norm(f)            # = norm(f, "fro") = sqrt(integral of |f|^2)
    norm(f, 2)         # largest singular value ("op", "operator")
    norm(f, "nuc")     # sum of singular values ("nuclear")
    norm(f, Inf)       # global maximum of |f| ("inf", "max")
    normF, normloc = norm(f, Inf; nargout = 2)
    norm(f, p)         # p even: (integral of f^p)^(1/p)

Norm of a SEPARABLEAPPROX (port of @separableApprox/norm.m).  The 1-norm and
the -Inf norm are not implemented.
"""
norm(f::SeparableApprox; nargout::Int = 1) = _sa_norm(f, "fro"; nargout = nargout)
norm(f::SeparableApprox, p::Real; nargout::Int = 1) = _sa_norm(f, p; nargout = nargout)
norm(f::SeparableApprox, p::Union{AbstractString,Symbol}; nargout::Int = 1) =
    _sa_norm(f, p; nargout = nargout)
function _sa_norm(f::SeparableApprox, p; nargout::Int = 1)
    normloc = nothing
    if isempty(f)
        # Empty chebfun has norm 0.
        normF = Float64[]
    elseif p isa Number && p == 1
        cheb_error("CHEBFUN:SEPARABLEAPPROX:norm:norm", "SEPARABLEAPPROX does not support L1-norm, yet.")
    elseif _sa_streq(p, "fro")  # Definite integral of f.^2
        # L^2-norm is sum of squares of sv.
        normF = sqrt(sum(svdvals(f) .^ 2))
    elseif (p isa Number && p == Inf) || _sa_streq(p, ("inf", "max"))
        if isreal(f)
            Y, X = minandmax2(f; nargout = 2)
            normF, idx = findmax(abs.(Y))
            normloc = X[idx, :]
        else
            Y, X = minandmax2(times(conj(f), f); nargout = 2)
            normF, idx = findmax(sqrt.(abs.(Y)))
            normloc = X[idx, :]
        end
    elseif (p isa Number && p == -Inf) || _sa_streq(p, ("-inf", "min"))
        cheb_error("CHEBFUN:SEPARABLEAPPROX:norm:norm", "SEPARABLEAPPROX does not support this norm.")
    elseif (p isa Number && p == 2) || _sa_streq(p, ("op", "operator"))
        C, D, R = cdr(f; nargout = 3)
        L = mtimes(mtimes(C, D), ctranspose(R))
        s = svdvals(L)
        normF = s[1]
    elseif _sa_streq(p, ("nuc", "nuclear"))
        C, D, R = cdr(f; nargout = 3)
        L = mtimes(mtimes(C, D), ctranspose(R))
        normF = sum(svdvals(L))
    elseif p isa Real
        if abs(mround(p) - p) < eps()
            p = mround(p)
            fp = power(f, p)
            if mod(p, 2) == 0
                normF = mpower(sum2(fp), 1 / p)
            else
                cheb_error("CHEBFUN:SEPARABLEAPPROX:norm:norm", "p-norm must have p even for now.")
            end
        else
            cheb_error("CHEBFUN:SEPARABLEAPPROX:norm:norm", "SEPARABLEAPPROX does not support this norm.")
        end
    else
        cheb_error("CHEBFUN:SEPARABLEAPPROX:norm:unknown", "Unknown norm.")
    end
    return nargout > 1 ? (normF, normloc) : normF
end

# --------------------------------------------------------------- restrict ----
"""
    restrict(f, [a, b, c, d])
    restrict(f, g)        (g a CHEBFUN: compose(g, f))

Restrict a SEPARABLEAPPROX to the rectangle [a, b] x [c, d] (port of
@separableApprox/restrict.m).  A degenerate rectangle gives a value (a
point) or a CHEBFUN (a line).
"""
function restrict(f::SeparableApprox, dom)
    if _sa_isnumericarg(dom)
        if length(dom) == 4                   # Restrict to DOM.
            dom = Float64.(vec(collect(dom)))
            xlen = dom[2] - dom[1]
            ylen = dom[4] - dom[3]
            if xlen == 0 && ylen == 0         # DOM is a point.
                return feval(f, dom[1], dom[3])
            elseif xlen == 0                  # DOM is a vertical line
                cols = restrict(f.cols, dom[3:4])
                rows = _sa_rowmat(feval(f.rows, dom[1]))
                d = 1 ./ f.pivotValues
                # Set infinite values to zero.
                d[d .== Inf] .= 0
                return mtimes(mtimes(cols, _sa_diagm(d)), permutedims(rows))
            elseif ylen == 0                  # DOM is a horizontal line
                rows = restrict(f.rows, dom[1:2])
                cols = _sa_rowmat(feval(f.cols, dom[3]))
                d = 1 ./ f.pivotValues
                # Set infinite values to zero.
                d[d .== Inf] .= 0
                return mtimes(cols * _sa_diagm(d), transpose(rows))
            else                              # DOM is not degenerate
                f = copy(f)
                f.cols = restrict(f.cols, dom[3:4])
                f.rows = restrict(f.rows, dom[1:2])
                f.domain = dom
                return f
            end
        else
            cheb_error("CHEBFUN:SEPARABLEAPPROX:restrict:domain", "Domain not determined.")
        end
    elseif dom isa ChebFun
        return compose(dom, f)
    else
        cheb_error("CHEBFUN:SEPARABLEAPPROX:restrict:domain", "Unrecognizable domain.")
    end
end

# -------------------------------------------------------------------- flip ---
"""
    fliplr(f)

Flip a SEPARABLEAPPROX in the x-direction: g(x,y) = f(a+b-x, y) (port of
@separableApprox/fliplr.m).
"""
function fliplr(f::SeparableApprox)
    isempty(f) && return f
    f = copy(f)
    # Flip the row slices:
    f.rows = flipud(f.rows)
    return f
end

"""
    flipud(f)

Flip a SEPARABLEAPPROX in the y-direction: g(x,y) = f(x, c+d-y) (port of
@separableApprox/flipud.m).
"""
function flipud(f::SeparableApprox)
    isempty(f) && return f
    f = copy(f)
    # Flip the column slices:
    f.cols = flipud(f.cols)
    return f
end

"""
    flipdim(f, dim)

Flip a SEPARABLEAPPROX in the y-direction (dim = 1) or x-direction (dim = 2)
(port of @separableApprox/flipdim.m).
"""
function flipdim(f::SeparableApprox, dim)
    if length(dim) != 1
        cheb_error("CHEBFUN:SEPARABLEAPPROX:flipdim:badDim1", "DIM should be either 1 or 2.")
    end
    # Use the code in flipud and fliplr.
    if dim == 1
        return flipud(f)
    elseif dim == 2
        return fliplr(f)
    else
        cheb_error("CHEBFUN:SEPARABLEAPPROX:flipdim:badDim2", "Dimension not recognised.")
    end
end

# ---------------------------------------------------------------- squeeze ----
"""
    g = squeeze(f)

Squeeze a SEPARABLEAPPROX to one variable, if possible (port of
@separableApprox/squeeze.m): a row CHEBFUN if f depends only on x, a column
CHEBFUN if it depends only on y, otherwise f.
"""
function squeeze(f::SeparableApprox)
    # Check for an empty SEPARABLEAPPROX.
    isempty(f) && return ChebFun()    # Return an empty CHEBFUN because we are squeezing.

    # Get the low rank representation for f.
    cols, D, rows = cdr(f; nargout = 3)
    dom = f.domain

    local g
    if rank(f) == 1
        # If f is of rank 1, then it may be a function of just one variable:
        # Simplify rows and cols:
        cols = simplify(cols, nothing, "globaltol")
        rows = simplify(rows, nothing, "globaltol")
        newdomain = nothing
        if length(cols) == 1
            # If cols are constant then function of x.
            g = mtimes(_sa_rowmat(mean(cols)) * D, transpose(rows))
            newdomain = dom[1:2]
        elseif length(rows) == 1
            g = mtimes(cols, D * transpose(_sa_rowmat(mean(rows))))
            newdomain = dom[3:4]
        else
            g = f
        end
        if g isa Number || g isa AbstractArray{<:Number}
            g = chebfun(g, newdomain)
        end
    else
        g = f
    end
    if g isa ChebFun
        g = simplify(g, nothing, "globaltol")
    end
    return g
end

# ----------------------------------------------------------------- max/min ---
"""
    h = max(f)                 # chebfun of max along y: x -> max(f(x, :))
    h = max(f, nothing, dim)   # dim = 1 (y, default) or 2 (x)

Maximum of a SEPARABLEAPPROX in one direction (port of
@separableApprox/max.m).  Not always accurate to the expected precision; it
is computed from samples on a 2049 x 2049 grid.  For the global maximum use
`max2`.
"""
function Base.max(f::SeparableApprox, g::Union{Nothing,AbstractArray,SeparableApprox} = nothing, dim = 1)
    # Empty check:
    isempty(f) && cheb_error("CHEBFUN:SEPARABLEAPPROX:max:input", "SEPARABLEAPPROX is empty")
    # Do not allow max(F, G):
    if !_sa_isemptyarg(g)
        cheb_error("CHEBFUN:SEPARABLEAPPROX:max:twoSeparableApproxInputs",
                   "Unable to maximize two SEPARABLEAPPROX objects.")
    end
    ##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    # We have no idea how to achieve this in an efficient way. This is an
    # attempt to return a result, but typically it won't be accurate to more
    # than 4-5 digits.
    ##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    dom = f.domain
    n = 2049
    if dim == 1
        vals = sample(f, n, n)
        h = chebfun(vec(mmax(vals)), dom[1:2], "splitting", "on")
        return simplify(transpose(h), nothing, "globaltol")
    elseif dim == 2
        vals = sample(f, n, n)
        h = chebfun(vec(mmaxdim(vals, 2)), dom[3:4], "splitting", "on")
        return simplify(h, nothing, "globaltol")
    elseif dim == 0
        cheb_error("CHEBFUN:SEPARABLEAPPROX:max:dim",
                   "Dimension argument must be a positive integer scalar within indexing range.")
    else
        # return the SEPARABLEAPPROX. This is analogous to that MAX() command in
        # MATLAB.
        return f
    end
end
Base.maximum(f::SeparableApprox) = max(f)

"""
    h = min(f)
    h = min(f, nothing, dim)

Minimum of a SEPARABLEAPPROX in one direction: -max(-f, [], dim) (port of
@separableApprox/min.m).  For the global minimum use `min2`.
"""
function Base.min(f::SeparableApprox, g::Union{Nothing,AbstractArray,SeparableApprox} = nothing, dim = 1)
    # Empty check:
    isempty(f) && cheb_error("CHEBFUN:SEPARABLEAPPROX:min:input", "SEPARABLEAPPROX is empty")
    # Do not allow min(F, G).
    if !_sa_isemptyarg(g)
        cheb_error("CHEBFUN:SEPARABLEAPPROX:min:twoSeparableApproxInputs",
                   "Unable to minimise two SEPARABLEAPPROX objects.")
    end
    # min(f) = - max ( -f )
    return uminus(max(uminus(f), nothing, dim))
end
Base.minimum(f::SeparableApprox) = min(f)

"""
    Y = max2(f)
    Y, X = max2(f; nargout = 2)

Global maximum of a SEPARABLEAPPROX and its location (port of
@separableApprox/max2.m).
"""
function max2(f::SeparableApprox; nargout::Int = 1)
    isempty(f) && return nothing
    # Call MINANDMAX2:
    Y, X = minandmax2(f; nargout = 2)
    # Extract out maximum:
    return nargout > 1 ? (Y[2], X[2, :]) : Y[2]
end

"""
    Y = min2(f)
    Y, X = min2(f; nargout = 2)

Global minimum of a SEPARABLEAPPROX and its location (port of
@separableApprox/min2.m).
"""
function min2(f::SeparableApprox; nargout::Int = 1)
    isempty(f) && return nothing
    # Call MINANDMAX2:
    Y, X = minandmax2(f; nargout = 2)
    # Extract out minimum:
    return nargout > 1 ? (Y[1], X[1, :]) : Y[1]
end

"""
    mM = minandmax2est(f, N = 33)

Estimates of the minimum and maximum of a SEPARABLEAPPROX from samples on an
N x N grid: `mM = [min, max]` (port of @separableApprox/minandmax2est.m).
"""
function minandmax2est(f::SeparableApprox, N = nothing)
    isempty(f) && return [0.0, 0.0]
    if N === nothing || (N isa AbstractArray && isempty(N))
        # Default to N = 33:
        N = 33
    end
    # Sample f on an appropriate grid:
    vals = vec(sample(f, N, N))
    # Get min and max:
    return [mminimum(vals), mmaximum(vals)]
end

"""
    Y = minandmax2(f)
    Y, X = minandmax2(f; nargout = 2)

Global minimum and maximum of a SEPARABLEAPPROX (port of
@separableApprox/minandmax2.m): `Y = [min, max]`, `X` the 2 x 2 matrix of
their locations (`f(X[1,1], X[1,2]) = Y[1]`, `f(X[2,1], X[2,2]) = Y[2]`).

For rank > 1 an initial guess from a tensor-grid discretisation is refined
by an optimization algorithm.  MATLAB first tries FMINCON (Optimization
Toolbox) and falls back to FMINSEARCH; this port uses the FMINSEARCH path
(a Nelder-Mead implementation, `_sa_fminsearch`) on the unconstrained
problem obtained with the map x = For(sin(z)).
"""
function minandmax2(f::SeparableApprox; nargout::Int = 1)
    # check for empty SEPARABLEAPPROX.
    if isempty(f)
        return nargout > 1 ? (Float64[], Float64[]) : Float64[]
    end

    # This is a default implementation for separableApprox children that do
    # not have know how to properly implement this method.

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

    # Convert rows and columns to chebfuns.
    frows = simplify(chebfun(frows, dom[1:2], maxsize))
    fcols = simplify(chebfun(fcols, dom[3:4], maxsize))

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
        # We seek a fast initial guess. So we first truncate the
        # SEPARABLEAPPROX.
        ypts = chebpts(length(fcols), fcols.domain)
        xpts = chebpts(length(frows), frows.domain)
        cvals = feval_mat(fcols, ypts)
        rvals = feval_mat(frows, xpts)
        A = cvals * transpose(rvals)
        # Maximum entry in discretisation.
        _, ind = mfindmin(vec(A))
        row, col = _chebfun2_myind2sub(size(A), ind)
        X[1, 1] = xpts[col]
        X[1, 2] = ypts[row]
        Y[1] = feval(f, X[1, 1], X[1, 2])
        # Minimum entry in discretisation.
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
        cheb_error("CHEBFUN:SEPARABLEAPPROX:minandmax2:length", "Rank is too large.")
    end
    return nargout > 1 ? (Y, X) : Y
end

"""
    x, fval = _sa_fminsearch(fun, x0, TolX, TolFun; maxiter = 200*n, maxfev = 200*n)

Unconstrained minimization of `fun` by the Nelder-Mead simplex method, as
described by Lagarias, Reeds, Wright & Wright, "Convergence properties of
the Nelder-Mead simplex method in low dimensions", SIAM J. Optim. 9 (1998)
(the algorithm documented for MATLAB's FMINSEARCH): reflection 1,
expansion 2, contraction 1/2, shrink 1/2; initial simplex x0 plus 5%
perturbations of each coordinate (0.00025 for zero coordinates); stop when
the function values and the vertices of the simplex agree to TolFun and
TolX, or after 200*n iterations / function evaluations.
"""
function _sa_fminsearch(fun, x0::AbstractVector, TolX, TolFun;
                        maxiter = 200 * length(x0), maxfev = 200 * length(x0))
    n = length(x0)
    rho, chi, psi, sigma = 1.0, 2.0, 0.5, 0.5
    usual_delta = 0.05
    zero_term_delta = 0.00025

    v = zeros(n, n + 1)
    fv = zeros(n + 1)
    x0 = Float64.(collect(x0))
    v[:, 1] = x0
    fv[1] = fun(x0)
    fevals = 1
    for j in 1:n
        y = copy(x0)
        if y[j] != 0
            y[j] = (1 + usual_delta) * y[j]
        else
            y[j] = zero_term_delta
        end
        v[:, j+1] = y
        fv[j+1] = fun(y)
    end
    fevals += n
    p = sortperm(fv)
    fv = fv[p]
    v = v[:, p]
    itercount = 1

    while fevals < maxfev && itercount < maxiter
        if maximum(abs.(fv[1] .- fv[2:end])) <= max(TolFun, 10 * eps(fv[1])) &&
           maximum(abs.(v[:, 2:end] .- v[:, 1])) <= max(TolX, 10 * eps(maximum(v[:, 1])))
            break
        end
        # Centroid of the n best points:
        xbar = vec(sum(v[:, 1:n], dims = 2)) ./ n
        # Reflection:
        xr = (1 + rho) .* xbar .- rho .* v[:, end]
        fxr = fun(xr)
        fevals += 1
        how = ""
        if fxr < fv[1]
            # Expansion:
            xe = (1 + rho * chi) .* xbar .- rho * chi .* v[:, end]
            fxe = fun(xe)
            fevals += 1
            if fxe < fxr
                v[:, end] = xe
                fv[end] = fxe
            else
                v[:, end] = xr
                fv[end] = fxr
            end
        else
            if fxr < fv[n]
                v[:, end] = xr
                fv[end] = fxr
            else
                if fxr < fv[end]
                    # Outside contraction:
                    xc = (1 + psi * rho) .* xbar .- psi * rho .* v[:, end]
                    fxc = fun(xc)
                    fevals += 1
                    if fxc <= fxr
                        v[:, end] = xc
                        fv[end] = fxc
                    else
                        how = "shrink"
                    end
                else
                    # Inside contraction:
                    xcc = (1 - psi) .* xbar .+ psi .* v[:, end]
                    fxcc = fun(xcc)
                    fevals += 1
                    if fxcc < fv[end]
                        v[:, end] = xcc
                        fv[end] = fxcc
                    else
                        how = "shrink"
                    end
                end
                if how == "shrink"
                    for j in 2:n+1
                        v[:, j] = v[:, 1] .+ sigma .* (v[:, j] .- v[:, 1])
                        fv[j] = fun(v[:, j])
                    end
                    fevals += n
                end
            end
        end
        p = sortperm(fv)
        fv = fv[p]
        v = v[:, p]
        itercount += 1
    end
    return v[:, 1], fv[1]
end
