# Port of @chebfun3/feval.m, fevalt.m, chebpolyval3.m, sample.m, subsref.m,
# get.m, tucker.m and the simple queries (rank, length, size, vscale,
# isempty, iszero, isreal, isequal, isPeriodicTech, domainCheck,
# domainvolume, ndf), permute.m, squeeze.m, vertcat.m, disp.m / display.m.

# Evaluate an (array-valued) ChebFun at points x; always an n x m Matrix.
function _c3fm(F::ChebFun, x)
    xv = x isa Number ? [Float64(x)] : collect(vec(x))
    v = feval(F, xv)
    v isa Number && return fill(v, 1, 1)
    v isa AbstractVector && return reshape(v, :, 1)
    return v
end

# Tech of the first FUN of a ChebFun (MATLAB get(f.funs{1}, 'tech')).
_c3tech(F::ChebFun) = typeof(F.funs[1].onefun)

# A ChebFun2 type check that works before the chebfun2 component exists.
_c3isa(x, s::Symbol) = isdefined(@__MODULE__, s) && x isa getfield(@__MODULE__, s)

# --------------------------------------------------------------- feval ------
"""
    feval(f::ChebFun3, x, y, z)     /  f(x, y, z)

Evaluate the chebfun3 `f` (port of @chebfun3/feval.m).

* `x, y, z` numbers: a number;
* vectors of the same length: a vector (`f(x(i), y(i), z(i))`);
* matrices or 3D arrays of the same size (e.g. from `ndgrid`/`meshgrid`):
  an array of the same size;
* `f(x, :, :)` (use `:` or `":"`): a chebfun2 slice; `f(:, y, z)`: a ChebFun
  in x (similarly for the other variables); `f(:, :, :)` is `f`;
* `f(x, y, z)` with three ChebFuns (a curve): a ChebFun.
"""
function feval(f::ChebFun3, x, y, z)
    if isempty(f)
        return Float64[]
    end

    if x isa ChebFun && y isa ChebFun && z isa ChebFun
        xc = x; yc = y; zc = z
        return chebfun(VecOp(t -> feval(f, feval(xc, t), feval(yc, t), feval(zc, t))), x.domain)
    end

    rX, rY, rZ = rank(f; nargout = 3)
    isnum(a) = a isa Number || a isa AbstractArray{<:Number}
    iscol(a) = a isa Colon || (a isa Union{AbstractString,Symbol} && String(a) == ":")

    if isnum(x) && isnum(y) && isnum(z)          # f(x, y, z)
        if x isa Number && y isa Number && z isa Number
            return vectorCase_c3(f, [x], [y], [z])[1]
        end
        xa = x isa Number ? fill(x, size(y)) : x
        nd = _c3ndims(xa)
        n = size(xa)
        if nd == 2 && (size(xa, 1) == 1 || size(xa, 2) == 1)
            return reshape(vectorCase_c3(f, x, y, z), size(xa))
        elseif nd == 2 && min(size(xa, 1), size(xa, 2)) > 1
            xm = reshape(xa, size(xa, 1), size(xa, 2))
            ym = reshape(y, size(xa, 1), size(xa, 2))
            zm = reshape(z, size(xa, 1), size(xa, 2))
            out = _c3matrixCase(f, xm, ym, zm)
            if _c3sizediff(out, xm)
                out = permutedims(out)
            end
            return reshape(out, size(xa))
        elseif nd == 3          # The inputs are tensors.
            return _c3tensorCase(f, _c3as3(xa), _c3as3(y), _c3as3(z), size(_c3as3(xa)))
        else
            return reshape(vectorCase_c3(f, vec(x), vec(y), vec(z)), size(xa))
        end
    elseif iscol(x) && iscol(y) && iscol(z)        # f(:, :, :)
        return f
    elseif isnum(x) && iscol(y) && iscol(z)        # f(x, :, :)
        core = _c3squeeze(txm(ChebFun3, f.core, _c3fm(f.cols, x), 1))
        if rY == 1 || rZ == 1
            core = permutedims(core)
        end
        return chebfun2(mtimes(mtimes(f.tubes, permutedims(core)), transpose(f.rows)))
    elseif iscol(x) && isnum(y) && iscol(z)        # f(:, y, :)
        core = _c3squeeze(txm(ChebFun3, f.core, _c3fm(f.rows, y), 2))
        if rX == 1
            core = permutedims(core)
        end
        return chebfun2(mtimes(mtimes(f.tubes, permutedims(core)), transpose(f.cols)))
    elseif iscol(x) && iscol(y) && isnum(z)        # f(:, :, z)
        core = _c3squeeze(txm(ChebFun3, f.core, _c3fm(f.tubes, z), 3))
        return chebfun2(mtimes(mtimes(f.rows, permutedims(core)), transpose(f.cols)))
    elseif iscol(x) && isnum(y) && isnum(z)        # f(:, y, z)
        core = txm(ChebFun3, txm(ChebFun3, f.core, _c3fm(f.rows, y), 2), _c3fm(f.tubes, z), 3)
        out = mtimes(f.cols, _c3squeeze2(core))
        if out isa ChebFun
            out = simplify(out)
        end
        return out
    elseif isnum(x) && iscol(y) && isnum(z)        # f(x, :, z)
        core = adjoint(_c3squeeze2(txm(ChebFun3, txm(ChebFun3, f.core, _c3fm(f.cols, x), 1),
                                       _c3fm(f.tubes, z), 3)))
        out = mtimes(f.rows, Matrix(core))
        if out isa ChebFun
            out = simplify(out)
        end
        return out
    elseif isnum(x) && isnum(y) && iscol(z)        # f(x, y, :)
        core = _c3squeeze(txm(ChebFun3, txm(ChebFun3, f.core, _c3fm(f.cols, x), 1),
                              _c3fm(f.rows, y), 2))
        out = mtimes(f.tubes, core)
        if out isa ChebFun
            out = simplify(out)
        end
        return out
    end
    cheb_error("CHEBFUN:CHEBFUN3:feval:inputs", "Unrecognized inputs.")
end

# Evaluation at vectors (subfunction vectorCase).
function vectorCase_c3(f::ChebFun3, xVec, yVec, zVec)
    xv = xVec isa Number ? [xVec] : vec(collect(xVec))
    yv = yVec isa Number ? [yVec] : vec(collect(yVec))
    zv = zVec isa Number ? [zVec] : vec(collect(zVec))
    colsVals = _c3fm(f.cols, xv)     # So, colsVals(:,j) = feval(f.cols(:,j),xVec).
    rowsVals = _c3fm(f.rows, yv)
    tubesVals = _c3fm(f.tubes, zv)
    txm1 = _c3as3(txm(ChebFun3, f.core, colsVals, 1))    # N x r2 x r3
    N = size(txm1, 1)
    r2 = size(txm1, 2); r3 = size(txm1, 3)
    T = promote_type(eltype(txm1), eltype(rowsVals), eltype(tubesVals))
    out = zeros(T, N)
    for p in 1:N
        s = zero(T)
        for k in 1:r3
            t = zero(T)
            for j in 1:r2
                t += txm1[p, j, k] * rowsVals[p, j]
            end
            s += t * tubesVals[p, k]
        end
        out[p] = s
    end
    return out
end

# Evaluation at tensors (subfunction tensorCase).
function _c3tensorCase(f::ChebFun3, xeval, yeval, zeval, n)
    c(A, B) = all(A .- B .== 0)
    if c(xeval, xeval[:, 1:1, 1:1]) && c(yeval, yeval[1:1, :, 1:1]) && c(zeval, zeval[1:1, 1:1, :])
        # ndgrid
        colsVals = _c3fm(f.cols, xeval[:, 1, 1])
        rowsVals = _c3fm(f.rows, yeval[1, :, 1])
        tubesVals = _c3fm(f.tubes, zeval[1, 1, :])
        out = txm(ChebFun3, txm(ChebFun3, txm(ChebFun3, f.core, colsVals, 1), rowsVals, 2), tubesVals, 3)
    elseif c(xeval, xeval[1:1, 1:1, :]) && c(yeval, yeval[:, 1:1, 1:1]) && c(zeval, zeval[1:1, :, 1:1])
        colsVals = _c3fm(f.cols, xeval[1, 1, :])
        rowsVals = _c3fm(f.rows, yeval[:, 1, 1])
        tubesVals = _c3fm(f.tubes, zeval[1, :, 1])
        fCore = _c3permute(f.core, [2, 3, 1])
        out = txm(ChebFun3, txm(ChebFun3, txm(ChebFun3, fCore, colsVals, 3), rowsVals, 1), tubesVals, 2)
    elseif c(xeval, xeval[1:1, :, 1:1]) && c(yeval, yeval[1:1, 1:1, :]) && c(zeval, zeval[:, 1:1, 1:1])
        colsVals = _c3fm(f.cols, xeval[1, :, 1])
        rowsVals = _c3fm(f.rows, yeval[1, 1, :])
        tubesVals = _c3fm(f.tubes, zeval[:, 1, 1])
        fCore = _c3permute(f.core, [3, 1, 2])
        out = txm(ChebFun3, txm(ChebFun3, txm(ChebFun3, fCore, colsVals, 2), rowsVals, 3), tubesVals, 1)
    elseif c(xeval, xeval[1:1, :, 1:1]) && c(yeval, yeval[:, 1:1, 1:1]) && c(zeval, zeval[1:1, 1:1, :])
        # meshgrid
        colsVals = _c3fm(f.cols, xeval[1, :, 1])
        rowsVals = _c3fm(f.rows, yeval[:, 1, 1])
        tubesVals = _c3fm(f.tubes, zeval[1, 1, :])
        fCore = _c3permute(f.core, [2, 1, 3])
        out = txm(ChebFun3, txm(ChebFun3, txm(ChebFun3, fCore, rowsVals, 1), colsVals, 2), tubesVals, 3)
    else
        xx1 = permutedims(unfold(ChebFun3, xeval, 1))
        yy1 = permutedims(unfold(ChebFun3, yeval, 1))
        zz1 = permutedims(unfold(ChebFun3, zeval, 1))
        cols = [vectorCase_c3(f, xx1[:, i], yy1[:, i], zz1[:, i]) for i in 1:n[1]]
        fevalNew = reduce(hcat, cols)
        out = fold(ChebFun3, permutedims(fevalNew), collect(n), 1, [2, 3])
    end
    return reshape(out, n...)
end

# Evaluation at matrices (subfunction matrixCase).
function _c3matrixCase(f::ChebFun3, xeval, yeval, zeval)
    c(A, b) = all(A .- b .== 0)
    TT(a, b, cc) = txm(ChebFun3, txm(ChebFun3, txm(ChebFun3, f.core, a, 1), b, 2), cc, 3)
    if c(xeval, xeval[:, 1:1]) && c(yeval, yeval[1:1, :]) && c(zeval, zeval[1, 1])
        out = TT(_c3fm(f.cols, xeval[:, 1]), _c3fm(f.rows, yeval[1, :]), _c3fm(f.tubes, zeval[1, 1]))
        out = _c3squeeze2(out)
    elseif c(xeval, xeval[:, 1:1]) && c(yeval, yeval[1, 1]) && c(zeval, zeval[1:1, :])
        out = _c3squeeze(TT(_c3fm(f.cols, xeval[:, 1]), _c3fm(f.rows, yeval[1, 1]),
                            _c3fm(f.tubes, zeval[1, :])))
    elseif c(xeval, xeval[1, 1]) && c(yeval, yeval[:, 1:1]) && c(zeval, zeval[1:1, :])
        out = _c3squeeze(TT(_c3fm(f.cols, xeval[1, 1]), _c3fm(f.rows, yeval[:, 1]),
                            _c3fm(f.tubes, zeval[1, :])))
    elseif c(xeval, xeval[1:1, :]) && c(yeval, yeval[:, 1:1]) && c(zeval, zeval[1, 1])
        fCore = _c3permute(f.core, [2, 1, 3])
        out = txm(ChebFun3, txm(ChebFun3, txm(ChebFun3, fCore, _c3fm(f.rows, yeval[:, 1]), 1),
                                _c3fm(f.cols, xeval[1, :]), 2), _c3fm(f.tubes, zeval[1, 1]), 3)
        out = permutedims(_c3squeeze2(out))
    elseif c(xeval, xeval[1:1, :]) && c(yeval, yeval[1, 1]) && c(zeval, zeval[:, 1:1])
        out = permutedims(_c3squeeze(TT(_c3fm(f.cols, xeval[1, :]), _c3fm(f.rows, yeval[1, 1]),
                                        _c3fm(f.tubes, zeval[:, 1]))))
    elseif c(xeval, xeval[1, 1]) && c(yeval, yeval[1:1, :]) && c(zeval, zeval[:, 1:1])
        out = permutedims(_c3squeeze(TT(_c3fm(f.cols, xeval[1, 1]), _c3fm(f.rows, yeval[1, :]),
                                        _c3fm(f.tubes, zeval[:, 1]))))
    else
        out = vectorCase_c3(f, vec(xeval), vec(yeval), vec(zeval))
        out = reshape(out, size(xeval, 1), size(xeval, 2))
    end
    return out
end

(f::ChebFun3)(x, y, z) = subsref(f, "()", x, y, z)
(f::ChebFun3)(x) = subsref(f, "()", x)

# --------------------------------------------------------------- fevalt -----
"""
    W = fevalt(f::ChebFun3, x, y, z)

Port of @chebfun3/fevalt.m: evaluate `f` at the tensor product grid
`x x y x z` of the vectors `x`, `y`, `z` (a length(x) x length(y) x
length(z) array).
"""
function fevalt(f::ChebFun3, x, y, z)
    isempty(f) && return Float64[]
    fCore, fCols, fRows, fTubes = tucker(f; nargout = 4)
    colVals = _c3fm(fCols, vec(collect(x)))
    rowVals = _c3fm(fRows, vec(collect(y)))
    tubeVals = _c3fm(fTubes, vec(collect(z)))
    return _c3as3(txm(ChebFun3, txm(ChebFun3, txm(ChebFun3, fCore, colVals, 1), rowVals, 2), tubeVals, 3))
end

# --------------------------------------------------------- chebpolyval3 -----
"""
    V = chebpolyval3(f)
    V = chebpolyval3(f, m, n, p)
    core, colVals, rowVals, tubeVals = chebpolyval3(f, m, n, p; nargout = 4)

Port of @chebfun3/chebpolyval3.m: values of `f` on a tensor Chebyshev grid
of size `m x n x p` (default: the lengths of `f`).
"""
function chebpolyval3(f::ChebFun3, varargin...; nargout::Int = 1)
    isempty(f) && return Float64[]
    if length(varargin) == 0
        m, n, p = length(f; nargout = 3)
    elseif length(varargin) != 3
        cheb_error("CHEBFUN:CHEBFUN3:chebpolyval3:inputs", "Dimension not specified.")
    else
        m, n, p = varargin
    end
    core, cols, rows, tubes = tucker(f; nargout = 4)
    tech = chebfunpref().tech
    colVals = coeffs2vals(tech, chebcoeffs(cols, m))
    rowVals = coeffs2vals(tech, chebcoeffs(rows, n))
    tubeVals = coeffs2vals(tech, chebcoeffs(tubes, p))
    if nargout <= 1
        return _c3as3(txm(ChebFun3, txm(ChebFun3, txm(ChebFun3, core, colVals, 1), rowVals, 2), tubeVals, 3))
    end
    return core, colVals, rowVals, tubeVals
end

# --------------------------------------------------------------- sample -----
"""
    V = sample(f::ChebFun3)
    V = sample(f::ChebFun3, m, n, p)
    core, Cvals, Rvals, Tvals = sample(f, m, n, p; nargout = 4)

Port of @chebfun3/sample.m: values of `f` on a tensor grid of the points of
its technology (default size: the lengths of `f`, at least 51).
"""
function sample(f::ChebFun3, varargin...; nargout::Int = 1)
    isempty(f) && return Float64[]
    if length(varargin) == 3
        m, n, p = varargin
    else
        m, n, p = length(f; nargout = 3)
        m = max(m, 51)
        n = max(n, 51)
        p = max(p, 51)
    end
    fCore, fCols, fRows, fTubes = tucker(f; nargout = 4)
    Cvals = _c3mat(sample(fCols, m))
    Rvals = _c3mat(sample(fRows, n))
    Tvals = _c3mat(sample(fTubes, p))
    if nargout <= 1
        return _c3as3(txm(ChebFun3, txm(ChebFun3, txm(ChebFun3, fCore, Cvals, 1), Rvals, 2), Tvals, 3))
    end
    return fCore, Cvals, Rvals, Tvals
end

# -------------------------------------------------------------- subsref -----
"""
    subsref(f::ChebFun3, "()", x, y, z)    (f(x, y, z))
    subsref(f::ChebFun3, "()", G)          (f(G), G a ChebFun3v / chebfun2v / ChebFun with 3 columns)
    subsref(f::ChebFun3, ".", "cols")      (f.cols; use getproperty)
    subsref(f::ChebFun3, "{}", a, b, c, d, e, g)   (restrict)

Port of @chebfun3/subsref.m.
"""
function subsref(f::ChebFun3, typ::AbstractString, idx...)
    if typ == "()"
        if length(idx) == 3
            x, y, z = idx
            okarg(a) = a isa Number || a isa AbstractArray{<:Number} || a isa Colon ||
                       (a isa Union{AbstractString,Symbol} && String(a) == ":")
            if okarg(x) && okarg(y) && okarg(z)
                return feval(f, x, y, z)
            elseif x isa ChebFun && y isa ChebFun && z isa ChebFun
                return compose(hcat(x, y, z), f)
            elseif _c3isa(x, :ChebFun2) && _c3isa(y, :ChebFun2) && _c3isa(z, :ChebFun2)
                return compose(vcat(x, y, z), f)
            elseif x isa ChebFun3 && y isa ChebFun3 && z isa ChebFun3
                return compose(vcat(x, y, z), f)
            else
                cheb_error("CHEBFUN:CHEBFUN3:subsref:inputs3", "Unrecognized inputs.")
            end
        elseif length(idx) == 1 && (idx[1] isa ChebFun || idx[1] isa ChebFun3v ||
                                    _c3isa(idx[1], :ChebFun2v) || _c3isa(idx[1], :SphereFunv))
            return compose(idx[1], f)
        else
            cheb_error("CHEBFUN:CHEBFUN3:subsref:inputs",
                       "Can only evaluate at triples (X,Y,Z), a CHEBFUN with 3 columns, a CHEBFUN2V or a CHEBFUN3V.")
        end
    elseif typ == "."
        return get(f, idx[1])
    elseif typ == "{}"
        if length(idx) == 6
            return restrict(f, [idx...])
        else
            cheb_error("CHEBFUN:CHEBFUN3:subsref:dimensions", "Index exceeds chebfun3 dimensions.")
        end
    end
    cheb_error("CHEBFUN:CHEBFUN3:subsref:type", "Unknown subsref type.")
end

# ------------------------------------------------------------------ get -----
"""
    get(f::ChebFun3, prop)

Port of @chebfun3/get.m: `prop` is one of "cols", "rows", "tubes", "core",
"domain".
"""
function get(f::ChebFun3, propName::Union{AbstractString,Symbol})
    p = String(propName)
    if p == "cols"
        return f.cols
    elseif p == "rows"
        return f.rows
    elseif p == "tubes"
        return f.tubes
    elseif p == "core"
        return f.core
    elseif p == "domain"
        return f.domain
    end
    cheb_error("CHEBFUN:CHEBFUN3:get:propName", "$(p) is not a valid CHEBFUN3 property.")
end

# --------------------------------------------------------------- tucker -----
"""
    core = tucker(f)
    core, cols, rows, tubes = tucker(f; nargout = 4)

Port of @chebfun3/tucker.m: the Tucker representation of `f`
(`f = core x_1 cols x_2 rows x_3 tubes`).
"""
function tucker(f::ChebFun3; nargout::Int = 1)
    if isempty(f)
        return nargout <= 1 ? nothing : ntuple(_ -> nothing, nargout)
    end
    nargout <= 1 && return f.core
    return f.core, f.cols, f.rows, f.tubes
end

# ----------------------------------------------------------------- rank -----
"""
    r = rank(f::ChebFun3)                    (max of the Tucker ranks)
    r1, r2, r3 = rank(f::ChebFun3; nargout = 3)

Port of @chebfun3/rank.m: the multilinear (Tucker) rank of `f`, i.e., the
size of its core tensor ((0, 0, 0) for the zero function).
"""
function rank(F::ChebFun3; nargout::Int = 1)
    r = collect(size(F.core))
    if all(F.core .== 0)
        r = [0, 0, 0]
    end
    nargout <= 1 && return maximum(r)
    return r[1], r[2], r[3]
end

# --------------------------------------------------------------- length -----
"""
    n = length(f::ChebFun3)                   (max of the lengths)
    m, n, p = length(f::ChebFun3; nargout = 3)

Port of @chebfun3/length.m: the number of Chebyshev (or Fourier) points of
`f` in each direction (1 for the zero function).
"""
function Base.length(F::ChebFun3; nargout::Int = 1)
    if isempty(F)
        return nargout <= 1 ? Int[] : (Int[], Int[], Int[])
    end
    if iszero(F)
        return nargout <= 1 ? 1 : (1, 1, 1)
    end
    m = length(F.cols)
    n = length(F.rows)
    p = length(F.tubes)
    nargout <= 1 && return max(m, n, p)
    return m, n, p
end

# ----------------------------------------------------------------- size -----
"""
    size(f::ChebFun3)       = (Inf, Inf, Inf)
    size(f::ChebFun3, dim)  = Inf

Port of @chebfun3/size.m.
"""
Base.size(f::ChebFun3) = (Inf, Inf, Inf)
function Base.size(f::ChebFun3, dim::Integer)
    if dim == 1 || dim == 2 || dim == 3
        return Inf
    end
    cheb_error("CHEBFUN:CHEBFUN3:size:outputs", "Too many output arguments.")
end

# --------------------------------------------------------------- vscale -----
"""
    vscale(f::ChebFun3)

Port of @chebfun3/vscale.m: the vertical scale of `f` (max of |f| on a
tensor grid of at most 41^3 points).
"""
function vscale(f::ChebFun3)
    isempty(f) && return 0.0
    techCol = _c3tech(f.cols)
    m, n, p = length(f; nargout = 3)
    m = min(max(m, 9), 41)
    n = min(max(n, 9), 41)
    p = min(max(p, 9), 41)    # cannot afford to go over 41x41x41.
    dom = f.domain
    x = _c3mypoints(m, dom[1:2], techCol)
    y = _c3mypoints(n, dom[3:4], techCol)
    z = _c3mypoints(p, dom[5:6], techCol)
    xx, yy, zz = _c3ndgrid(x, y, z)
    vals = feval(f, xx, yy, zz)
    return mmaximum(vec(abs.(vals)))
end
function _c3mypoints(n, dom, tech)
    if tech === ChebTech2
        return chebpts(n, dom, 2)
    elseif tech === ChebTech1
        return chebpts(n, dom, 1)
    elseif tech === TrigTech
        return trigpts(n, dom)
    end
    cheb_error("CHEBFUN:CHEBFUN3:vscale:mypoints:techType", "Unrecognized technology")
end

# -------------------------------------------------------------- queries -----
"""
    isempty(f::ChebFun3)

Port of @chebfun3/isempty.m.
"""
Base.isempty(f::ChebFun3) = isempty(f.cols) && isempty(f.rows) && isempty(f.tubes)

"""
    iszero(f::ChebFun3)

Port of @chebfun3/iszero.m: true if `f` is identically zero on its domain.
"""
function Base.iszero(f::ChebFun3)
    isempty(f) && return true      # (MATLAB: norm([], inf) == 0)
    fCore, fCols, fRows, fTubes = tucker(f; nargout = 4)
    if norm(vec(fCore), Inf) == 0
        return true
    end
    dom = f.domain
    x = linspace(dom[1], dom[2], 10)
    y = linspace(dom[3], dom[4], 10)
    z = linspace(dom[5], dom[6], 10)
    vals = fevalt(f, x, y, z)
    if norm(vec(vals), Inf) > 0
        return false
    end
    rk1, rk2, rk3 = rank(f; nargout = 3)
    out_cols = [iszero(fCols[:, j]) for j in 1:rk1]
    out_rows = [iszero(fRows[:, j]) for j in 1:rk2]
    out_tubes = [iszero(fTubes[:, j]) for j in 1:rk3]
    return all(out_cols) || all(out_rows) || all(out_tubes)
end

"""
    isreal(f::ChebFun3)

Port of @chebfun3/isreal.m.
"""
function Base.isreal(f::ChebFun3)
    isempty(f) && return true
    fCore, fCols, fRows, fTubes = tucker(f; nargout = 4)
    return isreal(fCore) && isreal(fCols) && isreal(fRows) && isreal(fTubes)
end

"""
    isequal(f::ChebFun3, g::ChebFun3)

Port of @chebfun3/isequal.m.
"""
function Base.isequal(f::ChebFun3, g::ChebFun3)
    if isempty(f)
        return isempty(g)
    end
    fCore, fCols, fRows, fTubes = tucker(f; nargout = 4)
    gCore, gCols, gRows, gTubes = tucker(g; nargout = 4)
    return isequal(fCore, gCore) & isequal(fCols, gCols) & isequal(fRows, gRows) &
           isequal(fTubes, gTubes)
end

"""
    isPeriodicTech(f::ChebFun3)

Port of @chebfun3/isPeriodicTech.m: true if all factor quasimatrices of `f`
use a periodic technology.
"""
isPeriodicTech(f::ChebFun3) = isPeriodicTech(f.cols) & isPeriodicTech(f.rows) &
                              isPeriodicTech(f.tubes)

"""
    domainCheck(f::ChebFun3, g::ChebFun3)

Port of @chebfun3/domainCheck.m: true if `f` and `g` have the same domain.
"""
function domainCheck(f::ChebFun3, g::ChebFun3)
    if isempty(f) && isempty(g)
        return true
    elseif xor(isempty(f), isempty(g))
        return false
    end
    _, fCols, fRows, fTubes = tucker(f; nargout = 4)
    _, gCols, gRows, gTubes = tucker(g; nargout = 4)
    return domainCheck(fCols, gCols) & domainCheck(fRows, gRows) & domainCheck(fTubes, gTubes)
end

"""
    domainvolume(f::ChebFun3)

Port of @chebfun3/domainvolume.m: the volume of the domain of `f`.
"""
function domainvolume(f::ChebFun3)
    isempty(f) && return 0.0
    dom = f.domain
    return (dom[2] - dom[1]) * (dom[4] - dom[3]) * (dom[6] - dom[5])
end

"""
    ndf(f::ChebFun3)

Port of @chebfun3/ndf.m: number of degrees of freedom (parameters) needed to
represent `f`.
"""
function ndf(f::ChebFun3)
    isempty(f) && return 0
    r1, r2, r3 = rank(f; nargout = 3)
    m, n, p = length(f; nargout = 3)
    return r1 * m + r2 * n + r3 * p + length(f.core)
end

# -------------------------------------------------------------- permute -----
"""
    g = permute(f::ChebFun3, dims)

Port of @chebfun3/permute.m: permute the variables of `f`
(`g(x1, x2, x3) = f(...)` with the order `dims`, e.g. `[2, 1, 3]`).
"""
function permute(f::ChebFun3, dims = nothing)
    isempty(f) && return ChebFun3()
    dims === nothing && cheb_error("MATLAB:minrhs", "Not enough input arguments.")
    g = copy(f)
    dom = f.domain
    dims = collect(Int, vec([dims;]))
    if dims == [1, 2, 3]
        return g
    elseif dims == [1, 3, 2]
        g.rows, g.tubes = f.tubes, f.rows
        g.domain = dom[[1, 2, 5, 6, 3, 4]]
    elseif dims == [2, 1, 3]
        g.cols, g.rows = f.rows, f.cols
        g.domain = dom[[3, 4, 1, 2, 5, 6]]
    elseif dims == [2, 3, 1]
        g.cols, g.rows, g.tubes = f.rows, f.tubes, f.cols
        g.domain = dom[[3, 4, 5, 6, 1, 2]]
    elseif dims == [3, 1, 2]
        g.rows, g.cols, g.tubes = f.cols, f.tubes, f.rows
        g.domain = dom[[5, 6, 1, 2, 3, 4]]
    elseif dims == [3, 2, 1]
        g.cols, g.tubes = f.tubes, f.cols
        g.domain = dom[[5, 6, 3, 4, 1, 2]]
    else
        return g
    end
    g.core = permutedims(f.core, dims)
    return g
end

# -------------------------------------------------------------- squeeze -----
"""
    g = squeeze(f::ChebFun3)

Port of @chebfun3/squeeze.m: a chebfun3 that depends only on one or two of
its variables is converted to a ChebFun or a chebfun2.
"""
function squeeze(f::ChebFun3)
    isempty(f) && return ChebFun()
    core, cols, rows, tubes = tucker(f; nargout = 4)
    dom = f.domain
    rX, rY, rZ = rank(f; nargout = 3)
    cols = simplify(cols, nothing, "globaltol")
    rows = simplify(rows, nothing, "globaltol")
    tubes = simplify(tubes, nothing, "globaltol")
    c1(F) = _c3coeffsOf(F)
    if rX == 1 && rY == 1 && rZ == 1
        if length(cols) == 1 && length(rows) == 1
            newCore = _c3squeeze(txm(ChebFun3, txm(ChebFun3, core, c1(cols), 1), c1(rows), 1))
            return chebfun(mtimes(_c3scalar(newCore), tubes), dom[5:6])
        elseif length(cols) == 1 && length(tubes) == 1
            newCore = _c3squeeze(txm(ChebFun3, txm(ChebFun3, core, c1(cols), 1), c1(tubes), 3))
            return chebfun(mtimes(_c3scalar(newCore), rows), dom[3:4])
        elseif length(rows) == 1 && length(tubes) == 1
            newCore = _c3squeeze(txm(ChebFun3, txm(ChebFun3, core, c1(rows), 2), c1(tubes), 3))
            return chebfun(mtimes(_c3scalar(newCore), cols), dom[1:2])
        end
        return f
    elseif rX == 1 && length(cols) == 1
        newCore = _c3squeeze(txm(ChebFun3, core, c1(cols), 1))
        return chebfun2(mtimes(mtimes(rows, newCore), transpose(tubes)), dom[3:6])
    elseif rY == 1 && length(rows) == 1
        newCore = _c3squeeze(txm(ChebFun3, core, c1(rows), 2))
        return chebfun2(mtimes(mtimes(cols, newCore), transpose(tubes)), [dom[1:2]; dom[5:6]])
    elseif rZ == 1 && length(tubes) == 1
        newCore = _c3squeeze(txm(ChebFun3, core, c1(tubes), 3))
        return chebfun2(mtimes(mtimes(cols, newCore), transpose(rows)), dom[1:4])
    end
    return f
end
# MATLAB `F.coeffs` of a (single-FUN) chebfun: the coefficient matrix.
_c3coeffsOf(F::ChebFun) = F.funs[1].onefun.coeffs
_c3scalar(A::AbstractArray) = length(A) == 1 ? A[1] : A
_c3scalar(a::Number) = a

# -------------------------------------------------------------- vertcat -----
"""
    vcat(f::ChebFun3, g::ChebFun3[, h::ChebFun3])   ([f; g; h])

Port of @chebfun3/vertcat.m: a ChebFun3v.
"""
function Base.vcat(f::ChebFun3, rest::Union{ChebFun3,ChebFun3v}...)
    varargin = (f, rest...)
    if length(varargin) == 1
        return f
    elseif length(varargin) <= 3
        if varargin[2] isa ChebFun3v
            F = varargin[2]
            if F.nComponents > 2
                cheb_error("CHEBFUN:CHEBFUN3:vertcat:tooManyComponents",
                           "Only CHEBFUN3V objects with 2 or 3 components are valid.")
            end
            Fc = F.components
            return chebfun3v([f, Fc[1], Fc[2]])
        elseif varargin[2] isa ChebFun3
            return chebfun3v(varargin...)
        else
            cheb_error("CHEBFUN:CHEBFUN3:vertcat:badInputs",
                       "Inputs must be either CHEBFUN3 or CHEBFUN3V objects.")
        end
    end
    cheb_error("CHEBFUN:CHEBFUN3:vertcat:tooManyInputs",
               "Cannot vertically concatenate more than three objects.")
end
vertcat(f::ChebFun3, rest...) = vcat(f, rest...)

# ----------------------------------------------------------------- disp -----
function Base.show(io::IO, F::ChebFun3)
    if isempty(F)
        print(io, "    empty chebfun3")
        return
    end
    dom = F.domain
    r1, r2, r3 = size(F.core, 1), size(F.core, 2), size(F.core, 3)
    vscl = vscale(F)
    m, n, p = length(F; nargout = 3)
    techCol = _c3tech(F.cols); techRow = _c3tech(F.rows); techTube = _c3tech(F.tubes)
    if techCol === TrigTech && techRow === TrigTech && techTube === TrigTech
        println(io, "   chebfun3 object  (trig)")
    else
        println(io, "   chebfun3 object ")
    end
    wid = maximum(length.(string.((r1, r2, r3))))
    pad(v) = rpad(string(v), wid)
    println(io, "   cols: Inf x $(pad(r1)) chebfun")
    println(io, "   rows: Inf x $(pad(r2)) chebfun")
    println(io, "  tubes: Inf x $(pad(r3)) chebfun")
    println(io, "   core: $r1 x $r2 x $r3")
    println(io, " length: $m, $n, $p")
    if all(floor.(dom) .== dom)
        d = Int.(dom)
        println(io, " domain: [$(d[1]), $(d[2])] x [$(d[3]), $(d[4])] x [$(d[5]), $(d[6])]")
    else
        g(v) = @sprintf("%.3g", v)
        println(io, " domain: [$(g(dom[1])), $(g(dom[2]))] x [$(g(dom[3])), $(g(dom[4]))] x [$(g(dom[5])), $(g(dom[6]))]")
    end
    print(io, " vertical scale = ", @sprintf("%.2g", vscl))
end
Base.show(io::IO, ::MIME"text/plain", F::ChebFun3) = show(io, F)
disp(F::ChebFun3) = (show(stdout, F); println())
