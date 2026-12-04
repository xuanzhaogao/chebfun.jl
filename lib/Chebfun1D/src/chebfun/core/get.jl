# Port of @chebfun/get.m.
#
# MATLAB cell arrays returned by GET are `Matrix{Any}` (nFuns x nCols) here.

"""
    out = get(f, prop, simpLevel = 2)

Port of @chebfun/get.m: get properties of a ChebFun (or Quasimatrix).  `prop`
(a string or Symbol) is one of

* `"domain"`, `"ends"`, `"vscale"`, `"hscale"`, `"ishappy"`;
* a field name: `"funs"`, `"pointValues"`, `"isTransposed"`;
* `"lval"`, `"rval"`: values at the ends of the domain;
* `"lval-local"`, `"rval-local"`, `"vscale-local"`, `"values"`, `"coeffs"`,
  `"points"`: the properties of each FUN (an nFuns x nCols matrix of
  numbers, or of cells (`Matrix{Any}`) when the sizes differ, as in MATLAB);
* `"exps"`/`"exponents"`, `"deltas"`, `"deltas-local"`, `"imps"`
  (deprecated).

`simpLevel` (0, 1 or 2) controls the simplification of the cell output as in
MATLAB.  In Julia, `f.prop` is the same as `get(f, "prop")` for properties
that are not fields.
"""
function get(f::Union{ChebFun,Quasimatrix}, prop::Union{Symbol,AbstractString},
             simpLevel::Integer = 2)
    prop = String(prop)
    if prop in ("domain", "ends")
        return domain(f)
    elseif prop == "vscale"
        return vscale(f)
    elseif prop == "hscale"
        return hscale(f)
    elseif prop == "ishappy"
        return ishappy(f)
    elseif prop in ("funs", "pointValues", "isTransposed")
        cols = f isa Quasimatrix ? f.columns : [f]
        out = Any[getfield(c, Symbol(prop)) for c in cols]
        return length(out) == 1 ? out[1] : out
    elseif prop == "lval"
        dom = domain(f)
        return feval(f, dom[1])
    elseif prop == "rval"
        dom = domain(f)
        return feval(f, dom[end])
    elseif prop == "lval-local"
        return _get_getSimpleNumericLocalProp(f, "lval", simpLevel)
    elseif prop == "rval-local"
        return _get_getSimpleNumericLocalProp(f, "rval", simpLevel)
    elseif prop == "vscale-local"
        return _get_getSimpleNumericLocalProp(f, "vscale", simpLevel)
    elseif prop in ("values", "coeffs", "points")
        return _get_getSimpleNumericLocalProp(f, prop, simpLevel)
    elseif prop in ("exps", "exponents")
        out = _get_getArbitraryLocalProp(f, "exponents", simpLevel)
        # Return a matrix if possible:
        if simpLevel > 1 && out isa AbstractMatrix{Any} && size(out, 2) == 1
            out = reduce(vcat, [rowmat(o) for o in out])
        end
        return out
    elseif prop == "deltas"
        out = _get_getArbitraryLocalProp(f, "deltas", 0)
        for k in 1:numColumns(f)
            colDeltaData = vec(out[k])

            # Pad the delta data so that it has the same number of rows:
            maxRows = maximum(size(A, 1) for A in colDeltaData)
            for j in eachindex(colDeltaData)
                A = colDeltaData[j]
                nRows = size(A, 1)
                nCols = size(A, 2)
                if nRows < maxRows
                    colDeltaData[j] = [A; zeros(maxRows - nRows, nCols)]
                end
            end
            colDeltaData = reduce(hcat, colDeltaData)

            if !isempty(colDeltaData)
                mag, loc = deltafun_mergeColumns(colDeltaData[2:end, :], colDeltaData[1:1, :])
                out[k] = [rowmat(loc); mag]
            else
                out[k] = zeros(0, 0)
            end
        end
        if length(out) == 1
            out = out[1]
        end
        return out
    elseif prop == "deltas-local"
        return _get_getArbitraryLocalProp(f, "deltas", simpLevel)
    elseif prop == "imps"
        cheb_warn("CHEBFUN:CHEBFUN:get:imps", "'imps' property is deprecated.  Use 'deltas' instead.")
        return get(f, "deltas")
    else
        cheb_error("CHEBFUN:CHEBFUN:get:badProp",
                   "'$(prop)' is not a recognized CHEBFUN property name.")
    end
end

_get_isTransposed(f::ChebFun) = f.isTransposed
_get_isTransposed(f::Quasimatrix) = f.columns[1].isTransposed

# Get a simple numeric local property (i.e., a property of the FUN objects)
# such as lval-local, coeffs, etc.  Here, "simple" means that the value of the
# property for an array-valued FUN can be obtained by horizontally
# concatenating the values of that property for each column.
function _get_getSimpleNumericLocalProp(f, prop, simpLevel)
    if f isa ChebFun   # Single column or array-valued CHEBFUN.
        out = _get_getSimpleNumericLocalPropArrayValued(f, prop)
    else               # Quasimatrix / array of CHEBFUNs.
        out = _get_getArbitraryLocalPropQuasimatrix(f, prop)
    end

    # Try to simplify the output if we can.
    if simpLevel > 0 && _get_canConvertCellOfCellsTo2DCellArray(out)
        out = reduce(hcat, out)
        if simpLevel > 1 && _get_canConvert2DCellArrayToNumeric(out)
            out = _get_cell2mat(out)
        end
    end

    if _get_isTransposed(f)
        out = permutedims(out)
    end
    return out
end

# Get the value of an arbitrary local property.  Here, "arbitrary" means that
# the property is not necessarily simple in the sense described above.
function _get_getArbitraryLocalProp(f, prop, simpLevel)
    if f isa ChebFun && numColumns(f) > 1
        # (MATLAB recurses without simpLevel here, which errors at its first
        # use; we pass it on.)
        return _get_getArbitraryLocalProp(cheb2quasi(f), prop, simpLevel)
    end

    out = _get_getArbitraryLocalPropQuasimatrix(f, prop)

    # Try to simplify the output if we can.
    if simpLevel > 0 && _get_canConvertCellOfCellsTo2DCellArray(out)
        out = reduce(hcat, out)
        if simpLevel > 1 && length(out) == 1
            out = out[1]
        end
    end

    if _get_isTransposed(f)
        out = permutedims(out)
    end
    return out
end

# Get a simple numeric local property from an array-valued CHEBFUN.  Returns a
# 1 x nCols cell (one entry per column) of nFuns x 1 cells (Matrix{Any}).
function _get_getSimpleNumericLocalPropArrayValued(f::ChebFun, prop)
    nCols = numColumns(f)
    nFuns = length(f.funs)

    tmp = Matrix{Any}(undef, nFuns, nCols)
    for j in 1:nFuns
        funPropVal = _get_mat(get(f.funs[j], prop))
        funPropValRows, funPropValCols = size(funPropVal)

        if funPropValCols == 1
            funPropVal = repeat(funPropVal, 1, nCols)
        elseif funPropValCols != nCols
            cheb_error("CHEBFUN:CHEBFUN:get:getSimpleNumericLocalPropArrayValued:notSimple",
                       "Property is not simple.")
        end

        for k in 1:nCols
            tmp[j, k] = funPropVal[:, k:k]
        end
    end

    out = Matrix{Any}(undef, 1, nCols)
    for k in 1:nCols
        out[k] = tmp[:, k:k]
    end
    return out
end

# Get a local property from a quasimatrix.  Returns a 1 x nCols cell (one
# entry per column) of nFuns x 1 cells (Matrix{Any}).
function _get_getArbitraryLocalPropQuasimatrix(f, prop)
    cols = f isa Quasimatrix ? f.columns : ChebFun[f]
    nCols = length(cols)
    out = Matrix{Any}(undef, 1, nCols)
    for k in 1:nCols
        nFuns = length(cols[k].funs)
        c = Matrix{Any}(undef, nFuns, 1)
        for j in 1:nFuns
            c[j, 1] = get(cols[k].funs[j], prop)
        end
        out[k] = c
    end
    return out
end

# Can a cell array of cell arrays be converted to a 2D cell array?  This is
# possible if every cell array in the given cell array has the same number of
# rows, since then we can just horizontally concatenate.
_get_canConvertCellOfCellsTo2DCellArray(out) =
    !any(Base.diff(vec([size(C, 1) for C in out])) .!= 0)

# Can a 2D cell array of numeric values be converted to a numeric array?
function _get_canConvert2DCellArrayToNumeric(out)
    nFuns, nCols = size(out)

    # If there's more than one FUN, each cell must have only one row.
    # Otherwise, they must all have the same number of rows.
    if nFuns > 1
        nRowsNeeded = 1
    else
        nRowsNeeded = size(_get_mat(out[1]), 1)
    end

    for j in 1:nFuns, k in 1:nCols
        if size(_get_mat(out[j, k]), 1) != nRowsNeeded
            return false
        end
    end
    return true
end

_get_mat(x::Number) = fill(x, 1, 1)
_get_mat(x::AbstractVector) = reshape(x, :, 1)
_get_mat(x::AbstractMatrix) = x
_get_mat(x) = x

# MATLAB cell2mat for a 2D cell array of matrices.
function _get_cell2mat(c::AbstractMatrix)
    rows = [reduce(hcat, [_get_mat(c[j, k]) for k in 1:size(c, 2)]) for j in 1:size(c, 1)]
    return reduce(vcat, rows)
end
