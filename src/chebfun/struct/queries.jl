# Queries of @chebfun objects (ChebFun and Quasimatrix): dimCheck,
# numColumns, length, size, isempty, ishappy, hscale, vscale, isequal,
# isfinite, isinf, isnan, isreal, issing, iszero, isdelta, isQuasi,
# isPeriodicTech.

"""
    dimCheck(f, g)  ->  1 or -1 (or an error)
    dimCheck(f, g, 1)  ->  1, -1 or 0

Port of @chebfun/dimCheck.m: check dimension compatibility of two CHEBFUN
objects.  Returns 1 if `numColumns(f) == numColumns(g)`, -1 if one of them
has a single column (implicit expansion, MATLAB >= 2016b), and otherwise
throws `CHEBFUN:CHEBFUN:dimCheck:dim` (or returns 0 if a third argument is
given).
"""
function dimCheck(f::AbstractChebfun, g::AbstractChebfun, varargin...)
    nf = numColumns(f)
    ng = numColumns(g)
    # Check dimensions:
    if nf == ng
        out = 1
    elseif nf == 1 || ng == 1
        out = -1
    else
        out = 0
    end
    # (MATLAB versions before 9.1 set out = 0 when out = -1; we emulate a
    # current MATLAB with implicit expansion.)
    if out == 0 && isempty(varargin)
        # Throw an error if requested (as the caller):
        cheb_error("CHEBFUN:CHEBFUN:dimCheck:dim", "Matrix dimensions must agree.")
    end
    return out
end

"""
    numColumns(f)

Port of @chebfun/numColumns.m: the number of columns of a column CHEBFUN (or
of rows of a row CHEBFUN), for array-valued CHEBFUNs and quasimatrices alike.
It is equivalent to `min(size(f))`.
"""
function numColumns(f::ChebFun)
    # An empty CHEBFUN has no columns:
    isempty(f) && return 0
    # Possible array-valued:
    return size(f.funs[1], 2)
end
function numColumns(F::Quasimatrix)
    isempty(F) && return 0
    numel(F) == 1 && return numColumns(F.columns[1])
    # A quasimatrix:
    return numel(F)
end

"""
    length(F)
    len, lenFuns = length(F; nargout=2)

Port of @chebfun/length.m: the length of a scalar-valued CHEBFUN (the sum of
the lengths of its FUNs); for a quasimatrix, the maximum length of the
columns.  With `nargout=2` also the lengths of the FUNs of `F` (a column
vector, a 1xK row for a row CHEBFUN), or NaN if `F` has several columns.
"""
function Base.length(F::AbstractChebfun; nargout::Int = 1)
    if isempty(F)
        out = 0
    else
        out = maximum(sum(Int[length(g) for g in col.funs]) for col in _quasimatrix_cols(F))
    end
    nargout > 1 || return out
    if numColumns(F) == 1
        F1 = _quasimatrix_col(F, 1)
        lengthFuns = Int[length(g) for g in F1.funs]
        if F1.isTransposed
            lengthFuns = permutedims(lengthFuns)
        end
    else
        lengthFuns = NaN
    end
    return out, lengthFuns
end

"""
    size(F)       -> (Inf, m) for a column CHEBFUN, (m, Inf) for a row CHEBFUN
    size(F, dim)

Port of @chebfun/size.m.  `m` is the number of columns (rows) of the
array-valued CHEBFUN or quasimatrix `F`.  Dimensions beyond 2 have size 1.
"""
function Base.size(f::AbstractChebfun)
    # Infinite dimension:
    infDim = Inf
    # Number of columns:
    numCols = numColumns(f)
    # Switch if F is transposed:
    if _quasimatrix_col(f, 1).isTransposed
        return (numCols, infDim)
    end
    return (infDim, numCols)
end
function Base.size(f::AbstractChebfun, dim::Real)
    infDim, numCols = size(f)
    if dim == 1
        return infDim
    elseif dim == 2
        return numCols
    elseif mround(dim) - dim != 0
        cheb_error("CHEBFUN:CHEBFUN:size:dim",
                   "Dimension argument must be a positive integer scalar within indexing range.")
    else
        # We do not allow tensors, so any further dimensions must have size 1.
        return 1
    end
end

"""
    isempty(f)

Port of @chebfun/isempty.m: true for an empty CHEBFUN (no FUNs, or an empty
first FUN).  A quasimatrix is never empty.
"""
Base.isempty(f::ChebFun) = !(length(f.funs) > 0 && !isempty(f.funs[1]))
function Base.isempty(F::Quasimatrix)
    numel(F) > 1 && return false
    numel(F) == 0 && return true
    return isempty(F.columns[1])
end

"""
    ishappy(f)

Port of @chebfun/ishappy.m: true if all the FUNs of all the columns of `f`
are happy.
"""
function ishappy(f::AbstractChebfun)
    out = true
    for col in _quasimatrix_cols(f), g in col.funs
        out = all(get(g, :ishappy))
        out || return false
    end
    return out
end

"""
    hscale(f)

Port of @chebfun/hscale.m: the infinity norm of the end points of the domain
of `f`, or 1 for an unbounded domain.
"""
function hscale(f::AbstractChebfun)
    # Compute INF norm of the domain:
    dom = _quasimatrix_col(f, 1).domain
    h = norm(dom[[1, end]], Inf)
    # Unbounded domains are defined to have hscale = 1:
    if isinf(h)
        h = 1.0
    end
    return h
end

"""
    vscale(F)
    vscale(F, "sup")

Port of @chebfun/vscale.m: an estimate of the maximum absolute value of `F`
(always a scalar, also for array-valued CHEBFUNs and quasimatrices).  The
values at the breakpoints are ignored unless `"sup"` is given (`"ess-sup"` is
the default).  An empty `F` gives an empty `Float64[]` (MATLAB `[]`).
"""
function vscale(F::AbstractChebfun, supString = nothing)
    if isempty(F)
        return Float64[]
    end
    if supString === nothing
        # By default, we ignore values at the break points:
        ignoreBreaks = true
    else
        s = String(supString)
        if s == "ess-sup"          # This is the same as default.
            ignoreBreaks = true
        elseif s == "sup"
            ignoreBreaks = false   # Don't ignore break point values.
        else
            cheb_error("CHEBFUN:CHEBFUN:vscale:unknownFlag", "unknown flag passed.")
        end
    end
    out = 0.0
    for col in _quasimatrix_cols(F)
        # Get the local vscales (MATLAB get(F(k), 'vscale-local')):
        v = _vscale_vscaleLocal(col)
        # Compute the maximum:
        out = mmax(out, mmaximum(vec(v)))
        if !ignoreBreaks
            out = mmax(out, mmaximum(vec(abs.(col.pointValues))))
        end
    end
    return out
end

# get(f, 'vscale-local') for a ChebFun f: the vscales of the FUNs (one row per
# FUN, one column per column of f).
function _vscale_vscaleLocal(f::ChebFun)
    nCols = numColumns(f)
    rows = Matrix{Float64}[]
    for g in f.funs
        v = rowmat(get(g, :vscale))
        if size(v, 2) == 1 && nCols > 1
            v = repeat(v, 1, nCols)
        end
        push!(rows, Float64.(v))
    end
    return vcat(rows...)
end

"""
    isequal(f, g)

Port of @chebfun/isequal.m: true if the CHEBFUN objects `f` and `g` have
identical breakpoints, orientation, number of columns, point values (to
`10*eps`) and FUNs.
"""
function Base.isequal(f::AbstractChebfun, g::AbstractChebfun)
    # Check the empty case:
    if isempty(f) && isempty(g)
        return true
    end
    # Check the domains, transpose states, and the number of columns match:
    if !domainCheck(f, g) ||
       _quasimatrix_col(f, 1).isTransposed != _quasimatrix_col(g, 1).isTransposed ||
       numColumns(f) != numColumns(g)
        return false
    end
    if numel(f) == 1 && numel(g) == 1
        # Array-valued CHEBFUN case:
        return _isequal_columnIsequal(f, g)
    end
    # QUASIMATRIX case:
    fc = mat2cell(f)
    gc = mat2cell(g)
    # Loop over the columns:
    out = true
    for k in eachindex(fc)
        out = _isequal_columnIsequal(fc[k], gc[k])
        out || break
    end
    return out
end

function _isequal_columnIsequal(f::ChebFun, g::ChebFun)
    # Check the number of FUNs:
    if length(f.funs) != length(g.funs)
        return false
    end
    # Check the pointValues:
    tol = 1e1 * eps()
    if norm(vec(f.pointValues) .- vec(g.pointValues), Inf) > tol
        return false
    end
    # Check the FUNs:
    for j in eachindex(f.funs)
        if !isequal(f.funs[j], g.funs[j])
            return false
        end
    end
    # If everything matched up, f and g must be the same:
    return true
end

"""
    isfinite(F)

Port of @chebfun/isfinite.m: false if `F` has infinite values (in its point
values or FUNs).  (As in MATLAB, for a quasimatrix the result is true if any
column is finite.)
"""
function Base.isfinite(F::AbstractChebfun)
    out = Bool[_isfinite_columnIsfinite(col) for col in _quasimatrix_cols(F)]
    return any(out)
end

function _isfinite_columnIsfinite(f::ChebFun)
    # Check for infinite breakpoint values:
    if any(x -> !isfinite(x), f.pointValues)
        return false
    end
    # Check for any infinite FUNs.
    for g in f.funs
        if mtrue(.!isfinite(g))
            return false
        end
    end
    return true
end

"""
    isinf(f)

Port of @chebfun/isinf.m: `!isfinite(f)`.
"""
Base.isinf(f::AbstractChebfun) = !isfinite(f)

"""
    isnan(F)

Port of @chebfun/isnan.m: true if `F` has any NaN values (point values or
FUNs).  Empty CHEBFUNs are not NaN.
"""
function Base.isnan(F::AbstractChebfun)
    # Empty CHEBFUNs are not NaN.
    if isempty(F)
        return false
    end
    # (MATLAB passes the whole array F to columnIsnan, which errors for a
    # quasimatrix; we test each column.)
    out = Bool[_isnan_columnIsnan(col) for col in _quasimatrix_cols(F)]
    return any(out)
end

function _isnan_columnIsnan(f::ChebFun)
    # Check for NaN pointValues:
    if any(isnan, f.pointValues)
        return true
    end
    # Check for NaN FUNs.
    for g in f.funs
        if mtrue(isnan(g))
            return true
        end
    end
    return false
end

"""
    isreal(F)

Port of @chebfun/isreal.m: true if `F` has no imaginary part.  (As MATLAB
narrows complex data with zero imaginary part, this is a value test.)
"""
function Base.isreal(F::AbstractChebfun)
    return all(_isreal_columnIsreal(col) for col in _quasimatrix_cols(F))
end

function _isreal_columnIsreal(f::ChebFun)
    # Check to see if the point values are real:
    if !isreal(f.pointValues)
        return false
    end
    # Check to see if each of the funs are real:
    for g in f.funs
        if !mtrue(isreal(g))
            return false
        end
    end
    return true
end

"""
    issing(f)

Port of @chebfun/issing.m: true if `f` has at least one FUN built on a
SINGFUN.
"""
issing(f::ChebFun) = any(issing(g) for g in f.funs)
issing(F::Quasimatrix) = any(issing(c) for c in F.columns)

"""
    iszero(F)
    iszero(F, tol)

Port of @chebfun/iszero.m: true if `F` is identically zero (or empty) on its
domain.  For an array-valued CHEBFUN or a quasimatrix one value per column is
returned (a 1xm Bool matrix, mx1 for a row CHEBFUN).
"""
function Base.iszero(F::AbstractChebfun, varargin...)
    # An empty CHEBFUN is zero:
    if isempty(F)
        return true
    end
    out = [rowmat(_iszero_columnIszero(col, varargin...)) for col in _quasimatrix_cols(F)]
    out = hcat(out...)
    if _quasimatrix_col(F, 1).isTransposed
        out = permutedims(out)
    end
    return length(out) == 1 ? out[1] : out
end

function _iszero_columnIszero(f::ChebFun, tol = nothing)
    # Choose a tolerance:
    if tol === nothing
        tol = vscale(f) * eps()
    end
    # pointValues:  (MATLAB compares the real parts.)
    out = mall(real.(f.pointValues) .<= tol)
    # Loop over each of the FUNs:
    k = 0
    while k < length(f.funs) && any(out)
        k += 1
        out = out .& iszero(f.funs[k])
    end
    return out
end

"""
    isdelta(f)

Port of @chebfun/isdelta.m: true if `f` has at least one FUN built on a
DELTAFUN.
"""
isdelta(f::ChebFun) = any(isdelta(g) for g in f.funs)
isdelta(F::Quasimatrix) = any(isdelta(c) for c in F.columns)

"""
    isQuasi(f)

Port of @chebfun/isQuasi.m: true for a quasimatrix (`numel(f) > 1`).
"""
isQuasi(f::AbstractChebfun) = numel(f) > 1

"""
    isPeriodicTech(f)

Port of @chebfun/isPeriodicTech.m: true if `f` is built on a TECH of periodic
functions (it is sufficient to test the first FUN).
"""
isPeriodicTech(f::ChebFun) = isPeriodicTech(f.funs[1])
isPeriodicTech(F::Quasimatrix) = isPeriodicTech(F.columns[1])
