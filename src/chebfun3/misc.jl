# @chebfun3: hosvd.m, simplify.m, restrict.m, chebcoeffs3.m, coeffs3.m,
# max.m, min.m, max2.m, min2.m, max3.m, min3.m, minandmax3.m,
# minandmax3est.m, norm.m, root.m.

# ---------------------------------------------------------------- hosvd -----
"""
    sv = hosvd(f::ChebFun3)
    sv, g = hosvd(f::ChebFun3; nargout = 2)
    sv, core, cols, rows, tubes = hosvd(f::ChebFun3; nargout = 5)

Port of @chebfun3/hosvd.m: the higher-order SVD of `f`.  `sv` is a vector of
the three vectors of modal singular values; `g` is `f` in HOSVD form (the
factor quasimatrices have orthonormal columns).
"""
function hosvd(f::ChebFun3; nargout::Int = 1)
    isempty(f) && return nothing
    Q1, R1 = qr(f.cols; nargout = 2)
    Q2, R2 = qr(f.rows; nargout = 2)
    Q3, R3 = qr(f.tubes; nargout = 2)
    tempCore = txm(ChebFun3, txm(ChebFun3, txm(ChebFun3, f.core, R1, 1), R2, 2), R3, 3)
    core, U1, U2, U3 = chebfun3_discreteHOSVD(tempCore)
    core = _c3as3(core)
    sv = Vector{Vector{Float64}}(undef, 3)
    sv[1] = [norm(core[i, :, :]) for i in 1:size(core, 1)]
    sv[2] = [norm(core[:, i, :]) for i in 1:size(core, 2)]
    sv[3] = [norm(core[:, :, i]) for i in 1:size(core, 3)]
    nargout == 1 && return sv
    cols = mtimes(Q1, U1)
    rows = mtimes(Q2, U2)
    tubes = mtimes(Q3, U3)  # All have 2 norm = 1, i.e., norm(Cols, 2) = 1.
    if nargout == 2
        g = ChebFun3()
        g.domain = f.domain
        g.cols = cols
        g.rows = rows
        g.tubes = tubes
        g.core = core
        return sv, g
    end
    return sv, core, cols, rows, tubes
end

# ------------------------------------------------------------- simplify -----
"""
    f = simplify(f::ChebFun3)
    f = simplify(f::ChebFun3, tol)
    f = simplify(f::ChebFun3, tol, "rank")

Port of @chebfun3/simplify.m: simplify the factor quasimatrices of `f`
(chop trailing coefficients relative to `tol`, with a global tolerance);
with a third argument, also truncate the Tucker rank using the HOSVD
(modal singular values below `tol`).
"""
function simplify(f::ChebFun3, varargin...)
    if length(varargin) == 0
        f = copy(f)
        f.cols = simplify(f.cols, nothing, "globaltol")
        f.rows = simplify(f.rows, nothing, "globaltol")
        f.tubes = simplify(f.tubes, nothing, "globaltol")
        return f
    elseif length(varargin) == 1
        tol = varargin[1]
        f = copy(f)
        f.cols = simplify(f.cols, tol, "globaltol")
        f.rows = simplify(f.rows, tol, "globaltol")
        f.tubes = simplify(f.tubes, tol, "globaltol")
        return f
    end
    tol = varargin[1]
    sv, F = hosvd(f; nargout = 2)
    tRankX = findlast(sv[1] .> tol)
    tRankY = findlast(sv[2] .> tol)
    tRankZ = findlast(sv[3] .> tol)
    tRankX === nothing && (tRankX = 0)
    tRankY === nothing && (tRankY = 0)
    tRankZ === nothing && (tRankZ = 0)
    g = ChebFun3()
    g.domain = F.domain
    g.cols = F.cols[:, 1:tRankX]
    g.rows = F.rows[:, 1:tRankY]
    g.tubes = F.tubes[:, 1:tRankZ]
    g.core = F.core[1:tRankX, 1:tRankY, 1:tRankZ]
    return g
end

# ------------------------------------------------------------- restrict -----
"""
    restrict(f::ChebFun3, dom)

Port of @chebfun3/restrict.m: restrict `f` to the cuboid `dom`
(`[a, b, c, d, e, g]`).  If some of the intervals are points, the result is
a number, a ChebFun or a chebfun2.
"""
function restrict(f::ChebFun3, dom)
    if !(dom isa AbstractArray{<:Number})
        cheb_error("CHEBFUN:CHEBFUN3:restrict:domain", "Unrecognizable domain.")
    end
    length(dom) == 6 || cheb_error("CHEBFUN:CHEBFUN3:restrict:domain", "Domain not determined.")
    dom = Float64.(vec(collect(dom)))
    xlen = dom[2] - dom[1]
    ylen = dom[4] - dom[3]
    zlen = dom[6] - dom[5]
    if xlen == 0 && ylen == 0 && zlen == 0
        return feval(f, dom[1], dom[3], dom[5])
    elseif xlen != 0 && ylen == 0 && zlen == 0
        cols = restrict(f.cols, dom[1:2])
        rows = _c3fm(f.rows, dom[3])
        tubes = _c3fm(f.tubes, dom[5])
        core = _c3squeeze2(txm(ChebFun3, txm(ChebFun3, f.core, rows, 2), tubes, 3))
        return chebfun(mtimes(cols, core))
    elseif xlen == 0 && ylen != 0 && zlen == 0
        cols = _c3fm(f.cols, dom[1])
        rows = restrict(f.rows, dom[3:4])
        tubes = _c3fm(f.tubes, dom[5])
        core = _c3squeeze2(txm(ChebFun3, txm(ChebFun3, f.core, cols, 1), tubes, 3))
        return chebfun(mtimes(rows, permutedims(core)))
    elseif xlen == 0 && ylen == 0 && zlen != 0
        cols = _c3fm(f.cols, dom[1])
        rows = _c3fm(f.rows, dom[3])
        tubes = restrict(f.tubes, dom[5:6])
        core = _c3squeeze(txm(ChebFun3, txm(ChebFun3, f.core, cols, 1), rows, 2))
        return chebfun(mtimes(tubes, core))
    elseif xlen == 0 && ylen != 0 && zlen != 0
        cols = _c3fm(f.cols, dom[1])
        rows = restrict(f.rows, dom[3:4])
        tubes = restrict(f.tubes, dom[5:6])
        core = _c3squeeze(txm(ChebFun3, f.core, cols, 1))
        return chebfun2(mtimes(mtimes(tubes, permutedims(core)), transpose(rows)))
    elseif xlen != 0 && ylen == 0 && zlen != 0
        cols = restrict(f.cols, dom[1:2])
        rows = _c3fm(f.rows, dom[3])
        tubes = restrict(f.tubes, dom[5:6])
        core = _c3squeeze(txm(ChebFun3, f.core, rows, 2))
        return chebfun2(mtimes(mtimes(tubes, permutedims(core)), transpose(cols)))
    elseif xlen != 0 && ylen != 0 && zlen == 0
        cols = restrict(f.cols, dom[1:2])
        rows = restrict(f.rows, dom[3:4])
        tubes = _c3fm(f.tubes, dom[5])
        core = _c3squeeze2(txm(ChebFun3, f.core, tubes, 3))
        return chebfun2(mtimes(mtimes(rows, permutedims(core)), transpose(cols)))
    end
    f = copy(f)
    f.cols = restrict(f.cols, dom[1:2])
    f.rows = restrict(f.rows, dom[3:4])
    f.tubes = restrict(f.tubes, dom[5:6])
    f.domain = dom
    return f
end

# ------------------------------------------------------- chebcoeffs3 --------
"""
    C = chebcoeffs3(f::ChebFun3)
    core, colsCoeffs, rowsCoeffs, tubesCoeffs = chebcoeffs3(f; nargout = 4)

Port of @chebfun3/chebcoeffs3.m: the tensor of Chebyshev coefficients of `f`.
"""
function chebcoeffs3(f::ChebFun3; nargout::Int = 1)
    isempty(f) && return Float64[]
    if iszero(f)
        return 0.0
    end
    core, cols, rows, tubes = tucker(f; nargout = 4)
    cols_coeffs = _c3mat(chebcoeffs(cols))
    rows_coeffs = _c3mat(chebcoeffs(rows))
    tubes_coeffs = _c3mat(chebcoeffs(tubes))
    if nargout <= 1
        return _c3as3(txm(ChebFun3, txm(ChebFun3, txm(ChebFun3, core, cols_coeffs, 1),
                                        rows_coeffs, 2), tubes_coeffs, 3))
    elseif nargout == 4
        return core, cols_coeffs, rows_coeffs, tubes_coeffs
    end
    cheb_error("CHEBFUN:CHEBFUN3:chebcoeffs3:outputs", "Incorrect number of outputs.")
end

"""
    C = coeffs3(f::ChebFun3)
    C = coeffs3(f::ChebFun3, m)            (m x m x m)
    C = coeffs3(f::ChebFun3, m, n, p)
    core, cc, rc, tc = coeffs3(f, ...; nargout = 4)

Port of @chebfun3/coeffs3.m: the m x n x p tensor of Chebyshev coefficients
of `f` (padded with zeros or truncated).
"""
function coeffs3(f::ChebFun3, varargin...; nargout::Int = 1)
    isempty(f) && return Float64[]
    nargin = 1 + length(varargin)
    if iszero(f)
        if nargin == 1
            m, n, p = length(f; nargout = 3)
        elseif nargin == 2
            m = varargin[1]; n = m; p = m
        else
            m, n, p = varargin
        end
        return zeros(m, n, p)
    end
    core, cols_coeffs, rows_coeffs, tubes_coeffs = chebcoeffs3(f; nargout = 4)
    if nargin == 2
        m = varargin[1]; n = m; p = m
    elseif nargin == 4
        m, n, p = varargin
    end
    if nargin > 1
        pad(C, k) = size(C, 1) < k ? [C; zeros(eltype(C), k - size(C, 1), size(C, 2))] : C[1:k, :]
        cols_coeffs = pad(cols_coeffs, m)
        rows_coeffs = pad(rows_coeffs, n)
        tubes_coeffs = pad(tubes_coeffs, p)
    end
    if nargout <= 1
        return _c3as3(txm(ChebFun3, txm(ChebFun3, txm(ChebFun3, core, cols_coeffs, 1),
                                        rows_coeffs, 2), tubes_coeffs, 3))
    elseif nargout <= 4
        return core, cols_coeffs, rows_coeffs, tubes_coeffs
    end
    cheb_error("CHEBFUN:CHEBFUN3:coeffs3:outputs", "Incorrect number of outputs.")
end

# -------------------------------------------------------------- max/min -----
"""
    h = max(f::ChebFun3)                 (max along x: a chebfun2)
    h = max(f::ChebFun3, nothing, dim)

Port of @chebfun3/max.m: the maximum of `f` along one variable, computed on
a 129^3 grid.  (The global maximum is `max3`.)
"""
function Base.max(f::ChebFun3, g = nothing, dim::Integer = 1)
    _c3maxmin(f, g, dim, true)
end
"""
    h = min(f::ChebFun3)                 (min along x: a chebfun2)
    h = min(f::ChebFun3, nothing, dim)

Port of @chebfun3/min.m.
"""
function Base.min(f::ChebFun3, g = nothing, dim::Integer = 1)
    _c3maxmin(f, g, dim, false)
end
Base.maximum(f::ChebFun3) = max3(f)
Base.minimum(f::ChebFun3) = min3(f)
function _c3maxmin(f::ChebFun3, g, dim, ismax::Bool)
    nm = ismax ? "max" : "min"
    if isempty(f)
        cheb_error("CHEBFUN:CHEBFUN3:$(nm):input", "CHEBFUN3 is empty")
    end
    if g !== nothing && !(g isa AbstractArray && isempty(g))
        cheb_error("CHEBFUN:CHEBFUN3:$(nm):twoCHEBFUN3Inputs",
                   "Unable to $(ismax ? "maximize" : "minimize") two CHEBFUN3 objects.")
    end
    red(A, d) = ismax ? _c3mmaxdims(A, d) : _c3mmindims(A, d)
    dom = f.domain
    n = 129
    if dim == 1
        vals = sample(f, n, n, n)
        h = chebfun2(_c3squeeze(red(vals, 1)), dom[3:6])
        return simplify(h)
    elseif dim == 2
        vals = sample(f, n, n, n)
        h = chebfun2(_c3squeeze(red(vals, 2)), [dom[1:2]; dom[5:6]])
        return simplify(h)
    elseif dim == 3
        vals = sample(f, n, n, n)
        h = chebfun2(_c3squeeze2(red(vals, 3)), dom[1:4])
        return simplify(h)
    elseif dim == 0
        cheb_error("CHEBFUN:CHEBFUN3:$(nm):dim",
                   ismax ? "Dimension argument must be a positive integer scalar within indexing range." :
                           "dim must be 1, 2, or 3.")
    end
    return f
end
# MATLAB max(A, [], d) / min(A, [], d) for a 3D array (NaNs ignored).
_c3mmaxdims(A, d) = mapslices(v -> mmaximum(vec(v)), A; dims = d)
_c3mmindims(A, d) = mapslices(v -> mminimum(vec(v)), A; dims = d)

"""
    h = max2(f::ChebFun3)                 (max along x and y: a ChebFun in z)
    h = max2(f::ChebFun3, nothing, dims)

Port of @chebfun3/max2.m.
"""
max2(f::ChebFun3, g = nothing, dims = [1, 2]) = _c3maxmin2(f, g, dims, true)
"""
    h = min2(f::ChebFun3)
    h = min2(f::ChebFun3, nothing, dims)

Port of @chebfun3/min2.m.
"""
min2(f::ChebFun3, g = nothing, dims = [1, 2]) = _c3maxmin2(f, g, dims, false)
function _c3maxmin2(f::ChebFun3, g, dims, ismax::Bool)
    nm = ismax ? "max2" : "min2"
    if isempty(f)
        cheb_error("CHEBFUN:CHEBFUN3:$(nm):input", "CHEBFUN3 is empty")
    end
    if g !== nothing && !(g isa AbstractArray && isempty(g))
        cheb_error("CHEBFUN:CHEBFUN3:max2:twoCHEBFUN3Inputs", "Unable to maximize two CHEBFUN3 objects.")
    end
    dom = f.domain
    n = 129
    dims = collect(vec([dims;]))
    red(A) = ismax ? mmaxdim(A, 2) : mmindim(A, 2)
    isd(a, b) = length(dims) == 2 && ((dims[1] == a && dims[2] == b) || (dims[1] == b && dims[2] == a))
    if isd(1, 2)
        vals = sample(f, n, n, n)
        temp = unfold(ChebFun3, vals, [3])
        return simplify(chebfun(red(temp), dom[5:6], "splitting", "on"))
    elseif isd(1, 3)
        vals = sample(f, n, n, n)
        temp = unfold(ChebFun3, vals, [2])
        return simplify(chebfun(red(temp), dom[3:4], "splitting", "on"))
    elseif isd(2, 3)
        vals = sample(f, n, n, n)
        temp = unfold(ChebFun3, vals, [1])
        return simplify(chebfun(red(temp), dom[1:2], "splitting", "on"))
    elseif all(dims .== 0)
        cheb_error("CHEBFUN:CHEBFUN3:$(nm):dims",
                   "Dimension arguments must be two positive integer scalars within indexing range.")
    end
    return f
end

"""
    val = max3(f::ChebFun3)
    val, pos = max3(f::ChebFun3; nargout = 2)

Port of @chebfun3/max3.m: global maximum of `f` (and its location).
"""
function max3(f::ChebFun3; nargout::Int = 1)
    if isempty(f)
        return nargout <= 1 ? Float64[] : (Float64[], Float64[])
    end
    vals, pos = minandmax3(f; nargout = 2)
    nargout <= 1 && return vals[2]
    return vals[2], pos[2, :]
end

"""
    val = min3(f::ChebFun3)
    val, pos = min3(f::ChebFun3; nargout = 2)

Port of @chebfun3/min3.m: global minimum of `f` (and its location).
"""
function min3(f::ChebFun3; nargout::Int = 1)
    vals, pos = minandmax3(f; nargout = 2)
    nargout <= 1 && return vals[1]
    return vals[1], pos[1, :]
end

"""
    vals = minandmax3(f::ChebFun3)
    vals, locs = minandmax3(f::ChebFun3; nargout = 2)

Port of @chebfun3/minandmax3.m: global minimum and maximum of `f`
(`vals = [min, max]`, `locs` a 2 x 3 matrix of locations).  The maxima are
located on a tensor grid, refined by an optimizer and then polished by one
Newton step.  (MATLAB uses fmincon when the Optimization Toolbox is
installed and fminsearch otherwise; this port uses the fminsearch branch,
with a Nelder-Mead implementation written from Lagarias et al. (1998).)
"""
function minandmax3(f::ChebFun3; nargout::Int = 1)
    if isempty(f)
        return nargout <= 1 ? Float64[] : (Float64[], Float64[])
    end
    doNewton = true   # Newton polishing?
    fCore, fCols, fRows, fTubes = tucker(f; nargout = 4)
    dom = f.domain
    locs = nothing
    vals = zeros(2)
    if iszero(f)
        l = [(dom[1] + dom[2]) / 2 (dom[3] + dom[4]) / 2 (dom[5] + dom[6]) / 2]
        locs = [l; l]
        vals = [0.0, 0.0]
    end

    # Maximum possible number of points in the tensor product grid:
    m, n, p = length(f; nargout = 3)
    if ndf(f) > 5e4
        m = min(m, 129)
        n = min(n, 129)
        p = min(p, 129)
    end
    xpts = chebpts(m, fCols.domain)
    ypts = chebpts(n, fRows.domain)
    zpts = chebpts(p, fTubes.domain)
    colVals = _c3fm(fCols, xpts)
    rowVals = _c3fm(fRows, ypts)
    tubeVals = _c3fm(fTubes, zpts)
    T = _c3as3(txm(ChebFun3, txm(ChebFun3, txm(ChebFun3, fCore, colVals, 1), rowVals, 2), tubeVals, 3))

    loc = zeros(2, 3)
    _, ind = mfindmin(vec(T))
    col, row, tub = _c3ind2sub3(size(T), ind)
    loc[1, :] = [xpts[col], ypts[row], zpts[tub]]
    vals = Any[feval(f, loc[1, 1], loc[1, 2], loc[1, 3]), 0.0]
    _, ind = mfindmax(vec(T))
    col, row, tub = _c3ind2sub3(size(T), ind)
    loc[2, :] = [xpts[col], ypts[row], zpts[tub]]
    vals[2] = feval(f, loc[2, 1], loc[2, 2], loc[2, 3])
    vals = [v for v in vals]

    # Optimization (the fminsearch branch of minandmax3.m):
    try
        map1 = createMap(BndFun, dom[1:2])
        map2 = createMap(BndFun, dom[3:4])
        map3 = createMap(BndFun, dom[5:6])
        loc[:, 1] = masin(map1.Inv.(loc[:, 1]))
        loc[:, 2] = masin(map2.Inv.(loc[:, 2]))
        loc[:, 3] = masin(map3.Inv.(loc[:, 3]))
        m1 = x -> map1.For.(sin.(x))
        m2 = x -> map2.For.(sin.(x))
        m3 = x -> map3.For.(sin.(x))
        f_mapped = x -> feval(f, m1(x[1]), m2(x[2]), m3(x[3]))
        minLoc, v1 = _chebfun3_fminsearch(x -> f_mapped(x), loc[1, :], eps(), eps())
        maxLoc, v2 = _chebfun3_fminsearch(x -> -f_mapped(x), loc[2, :], eps(), eps())
        vals = [v1, -v2]
        loc[1:2, 1] = m1([minLoc[1], maxLoc[1]])
        loc[1:2, 2] = m2([minLoc[2], maxLoc[2]])
        loc[1:2, 3] = m3([minLoc[3], maxLoc[3]])
        locs = copy(loc)
    catch err
        err isa InterruptException && rethrow()
    end

    if doNewton
        locsOld = copy(locs)
        valsOld = copy(vals)
        if _c3isOutOfDomain(locs, dom)
            return nargout <= 1 ? vals : (vals, locs)
        end
        H = _c3Hessian(f)
        gradF = grad(f)
        try
            k = 1 # k Newton iterations:
            for iter in 1:k
                locs[1, :] = _c3newton_opt(locs[1, :], H, gradF)
                vals[1] = feval(f, locs[1, 1], locs[1, 2], locs[1, 3])
                locs[2, :] = _c3newton_opt(locs[2, :], H, gradF)
                vals[2] = feval(f, locs[2, 1], locs[2, 2], locs[2, 3])
            end
        catch err
            if err isa SingularException || err isa LinearAlgebra.LAPACKException
                # (MATLAB: warning 'MATLAB:singularMatrix' -> keep old values.)
                locs = locsOld
                vals = valsOld
                return nargout <= 1 ? vals : (vals, locs)
            end
            rethrow()
        end
        if _c3isOutOfDomain(locs, dom)
            locs = locsOld
            vals = valsOld
        end
    end
    nargout <= 1 && return vals
    return vals, locs
end

# Hessian of f as a function returning a 3 x 3 matrix.
function _c3Hessian(f::ChebFun3)
    H11 = diff(f, 2, 1)
    H12 = diff(diff(f, 1, 2), 1, 1)
    H13 = diff(diff(f, 1, 3), 1, 1)
    H21 = diff(diff(f, 1, 1), 1, 2)
    H22 = diff(f, 2, 2)
    H23 = diff(diff(f, 1, 3), 1, 2)
    H31 = diff(diff(f, 1, 1), 1, 3)
    H32 = diff(diff(f, 1, 2), 1, 3)
    H33 = diff(f, 2, 3)
    return (x, y, z) -> [feval(H11, x, y, z) feval(H12, x, y, z) feval(H13, x, y, z);
                         feval(H21, x, y, z) feval(H22, x, y, z) feval(H23, x, y, z);
                         feval(H31, x, y, z) feval(H32, x, y, z) feval(H33, x, y, z)]
end

function _c3newton_opt(init, H, gradF)
    x = init[1]; y = init[2]; z = init[3]
    rhs = -vec(feval(gradF, x, y, z))
    Hm = H(x, y, z)
    h = Hm \ rhs
    if any(!isfinite, h)
        throw(SingularException(0))
    end
    return vec(init) .+ h
end

function _c3isOutOfDomain(locs, dom)
    if locs[1, 1] <= dom[1] || locs[1, 1] >= dom[2] ||
       locs[1, 2] <= dom[3] || locs[1, 2] >= dom[4] ||
       locs[1, 3] <= dom[5] || locs[1, 3] >= dom[6]
        return true
    elseif locs[2, 1] <= dom[1] || locs[2, 1] >= dom[2] ||
           locs[2, 2] <= dom[3] || locs[2, 2] >= dom[4] ||
           locs[2, 3] <= dom[5] || locs[2, 3] >= dom[6]
        return true
    end
    return false
end

"""
    x, fval = _chebfun3_fminsearch(fun, x0, tolFun, tolX)

Unconstrained minimisation by the Nelder-Mead simplex method, implemented
from the description of Lagarias, Reeds, Wright and Wright, "Convergence
properties of the Nelder-Mead simplex method in low dimensions", SIAM J.
Optim. 9 (1998), with the documented defaults of MATLAB's fminsearch
(reflection 1, expansion 2, contraction 1/2, shrink 1/2, initial simplex
perturbing each coordinate by 5% (0.00025 for zero coordinates), at most
200*n iterations and function evaluations).
"""
function _chebfun3_fminsearch(fun, x0, tolFun, tolX)
    n = length(x0)
    rho = 1.0; chi = 2.0; psi = 0.5; sigma = 0.5
    maxIter = 200 * n
    maxFunEvals = 200 * n
    x0 = Float64.(vec(collect(x0)))
    # (As in MATLAB, a complex-valued objective is allowed: comparisons use
    # the real parts, sorting is MATLAB's complex sort.)
    lt(a, b) = real(a) < real(b)
    le(a, b) = real(a) <= real(b)
    v = zeros(n, n + 1)
    f0 = fun(x0)
    fv = Vector{typeof(float(f0))}(undef, n + 1)
    v[:, 1] = x0
    fv[1] = f0
    usual_delta = 0.05
    zero_term_delta = 0.00025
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
    func_evals = n + 1
    perm = msortperm(fv)
    v = v[:, perm]; fv = fv[perm]
    itercount = 1
    while func_evals < maxFunEvals && itercount < maxIter
        if maximum(abs.(fv[1] .- fv[2:n+1])) <= max(tolFun, 10 * eps(abs(real(fv[1])))) &&
           maximum(abs.(v[:, 2:n+1] .- v[:, 1])) <= max(tolX, 10 * eps(maximum(v[:, 1])))
            break
        end
        # Compute the reflection point.
        xbar = vec(sum(v[:, 1:n]; dims = 2)) ./ n
        xr = (1 + rho) .* xbar .- rho .* v[:, end]
        fxr = fun(xr)
        func_evals += 1
        shrink = false
        if lt(fxr, fv[1])
            # Calculate the expansion point.
            xe = (1 + rho * chi) .* xbar .- rho * chi .* v[:, end]
            fxe = fun(xe)
            func_evals += 1
            if lt(fxe, fxr)
                v[:, end] = xe; fv[end] = fxe
            else
                v[:, end] = xr; fv[end] = fxr
            end
        else
            if lt(fxr, fv[n])
                v[:, end] = xr; fv[end] = fxr
            else
                # Perform contraction.
                if lt(fxr, fv[end])
                    # Contract outside.
                    xc = (1 + psi * rho) .* xbar .- psi * rho .* v[:, end]
                    fxc = fun(xc)
                    func_evals += 1
                    if le(fxc, fxr)
                        v[:, end] = xc; fv[end] = fxc
                    else
                        shrink = true
                    end
                else
                    # Contract inside.
                    xcc = (1 - psi) .* xbar .+ psi .* v[:, end]
                    fxcc = fun(xcc)
                    func_evals += 1
                    if lt(fxcc, fv[end])
                        v[:, end] = xcc; fv[end] = fxcc
                    else
                        shrink = true
                    end
                end
                if shrink
                    for j in 2:n+1
                        v[:, j] = v[:, 1] .+ sigma .* (v[:, j] .- v[:, 1])
                        fv[j] = fun(v[:, j])
                    end
                    func_evals += n
                end
            end
        end
        perm = msortperm(fv)
        v = v[:, perm]; fv = fv[perm]
        itercount += 1
    end
    return v[:, 1], fv[1]
end

"""
    mM = minandmax3est(f::ChebFun3, N = 25)

Port of @chebfun3/minandmax3est.m: estimate of the minimum and maximum of
`f` from its values on an N x N x N grid (`[min, max]`).
"""
function minandmax3est(f::ChebFun3, N = nothing)
    isempty(f) && return [0.0, 0.0]
    if N === nothing || (N isa AbstractArray && isempty(N))
        N = 25
    end
    vals = vec(sample(f, N, N, N))
    return [mminimum(vals), mmaximum(vals)]
end

# ----------------------------------------------------------------- norm -----
"""
    normF = norm(f::ChebFun3)                (Frobenius / L2 norm)
    normF = norm(f::ChebFun3, p)             (p = "fro", Inf, "max", or even p)
    normF, normloc = norm(f::ChebFun3, Inf; nargout = 2)

Port of @chebfun3/norm.m.
"""
norm(f::ChebFun3, p::Real; nargout::Int = 1) = _c3norm(f, p, nargout)
norm(f::ChebFun3, p = "fro"; nargout::Int = 1) = _c3norm(f, p, nargout)
function _c3norm(f::ChebFun3, p, nargout::Int)
    isempty(f) && return Float64[]
    normloc = nothing
    if p isa Number && p == 1
        cheb_error("CHEBFUN:CHEBFUN3:norm:norm", "CHEBFUN3 does not support L1-norm")
    elseif p isa Number && p == 2
        cheb_error("CHEBFUN:CHEBFUN3:norm:norm", "Not implemented")
    elseif _c3streq(p, "fro")
        sv = hosvd(f)
        normF = norm(sv[1])
    elseif (p isa Number && p == Inf) || _c3streq(p, ("inf", "max"))
        if isreal(f)
            vals, locs = minandmax3(f; nargout = 2)
            normF, idx = mfindmax(abs.(vals))
            normloc = locs[idx, :]
        else
            vals, locs = minandmax3(times(conj(f), f); nargout = 2)
            normF, idx = mfindmax(sqrt.(abs.(vals)))
            normloc = locs[idx, :]
        end
    elseif (p isa Number && p == -Inf) || _c3streq(p, ("-inf", "min"))
        cheb_error("CHEBFUN:CHEBFUN3:norm:norm", "Not implemented.")
    elseif _c3streq(p, ("op", "operator"))
        cheb_error("CHEBFUN:CHEBFUN3:norm:norm", "Not implemented.")
    elseif p isa Real
        if mod(p, 2) == 0
            normF = mpower(sum3(power(times(conj(f), f), p / 2)), 1 / p)
        else
            cheb_error("CHEBFUN:CHEBFUN3:norm:norm", "Not implemented.")
        end
    else
        cheb_error("CHEBFUN:CHEBFUN3:norm:unknown", "Unknown norm.")
    end
    nargout <= 1 && return normF
    return normF, normloc
end

# ----------------------------------------------------------------- root -----
"""
    r = root(f::ChebFun3, g::ChebFun3, h::ChebFun3)

Port of @chebfun3/root.m: one common root of `f`, `g` and `h` (grid search
for the minimum of `f^2 + g^2 + h^2` followed by Newton iterations).
"""
function root(f::ChebFun3, g::ChebFun3, h::ChebFun3)
    pref = chebfunpref()
    tol = pref.cheb3Prefs.chebfun3eps
    m = 161; n = m; p = m
    dom = f.domain
    xx = chebpts(m, dom[1:2])
    yy = chebpts(n, dom[3:4])
    zz = chebpts(p, dom[5:6])
    xx, yy, zz = _c3ndgrid(xx, yy, zz)
    f = rdivide(f, vscale(f))
    g = rdivide(g, vscale(g))
    h = rdivide(h, vscale(h))
    T = chebpolyval3(f, m, n, p) .^ 2 .+ chebpolyval3(g, m, n, p) .^ 2 .+
        chebpolyval3(h, m, n, p) .^ 2
    _, ind = mfindmin(vec(abs.(T)))
    indX, indY, indZ = _c3ind2sub3(size(T), ind)
    r = [xx[indX, indY, indZ], yy[indX, indY, indZ], zz[indX, indY, indZ]]
    diffF1, diffF2, diffF3 = grad(f; nargout = 3)
    diffG1, diffG2, diffG3 = grad(g; nargout = 3)
    diffH1, diffH2, diffH3 = grad(h; nargout = 3)
    Jac = (x, y, z) -> [feval(diffF1, x, y, z) feval(diffF2, x, y, z) feval(diffF3, x, y, z);
                        feval(diffG1, x, y, z) feval(diffG2, x, y, z) feval(diffG3, x, y, z);
                        feval(diffH1, x, y, z) feval(diffH2, x, y, z) feval(diffH3, x, y, z)]
    update = [1.0]
    iter = 1
    while norm(update) > 10 * tol && iter < 10
        update = Jac(r[1], r[2], r[3]) \ [feval(f, r[1], r[2], r[3]);
                                          feval(g, r[1], r[2], r[3]);
                                          feval(h, r[1], r[2], r[3])]
        r = r .- update
        iter = iter + 1
    end
    return reshape(r, 1, 3)
end

# ------------------------------------------------------------- outerProd ----
"""
    k = outerProd(f::ChebFun, g::ChebFun, h::ChebFun)

Port of the top-level outerProd.m: the chebfun3 `k(x,y,z) = sum_i
f_i(x) g_i(y) h_i(z)` of three (array-valued) ChebFuns with the same number
of columns (diagonal core).
"""
function outerProd(f, g, h)
    if isempty(f) || isempty(g) || isempty(h)
        return ChebFun3()
    end
    if !(f isa ChebFun) || !(g isa ChebFun) || !(h isa ChebFun)
        cheb_error("CHEBFUN:CHEBFUN3:outerProd:badInputs",
                   "Outer product must involve three chebfun objects.")
    end
    dom = [f.domain[[1, end]]; g.domain[[1, end]]; h.domain[[1, end]]]
    nf, ng, nh = numColumns(f), numColumns(g), numColumns(h)
    if nf == ng && nf == nh
        core = zeros(nf, ng, nh)
        for i in 1:nf
            core[i, i, i] = 1
        end
        return ChebFun3(f, g, h, core, dom)
    end
    cheb_error("CHEBFUN:CHEBFUN3:outerProd:sizes", "Sizes not consistent for outer product.")
end
