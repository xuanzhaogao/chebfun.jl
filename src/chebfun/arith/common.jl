# Private helpers shared by the files of the chebfun "arith" group.
#
# MATLAB code in @chebfun treats a CHEBFUN and an array of CHEBFUNs
# (quasimatrix) uniformly via numel(F) and F(k).  In Julia a quasimatrix is a
# `Quasimatrix` holding `columns::Vector{ChebFun}`.

# MATLAB numel(F) for chebfun objects.
_arith_numel(f::ChebFun) = 1
_arith_numel(f::Quasimatrix) = length(f.columns)

# MATLAB F(k) (built-in indexing of a chebfun array, as used inside methods).
_arith_col(f::ChebFun, k::Integer) =
    k == 1 ? f : cheb_error("MATLAB:badsubscript", "Index exceeds the number of array elements.")
_arith_col(f::Quasimatrix, k::Integer) = f.columns[k]

# MATLAB F(1).isTransposed.
_arith_istrans(f::ChebFun) = f.isTransposed
_arith_istrans(f::Quasimatrix) = isempty(f.columns) ? false : f.columns[1].isTransposed

# Build the MATLAB result of `for k = n:-1:1, h(k) = ...; end`: a single
# CHEBFUN if there is one column, otherwise a quasimatrix.
_arith_fromcols(cols::AbstractVector) =
    length(cols) == 1 ? cols[1] : Quasimatrix(convert(Vector{ChebFun}, collect(cols)))

# Apply a column-wise operation to each element of a chebfun array (MATLAB
# `for k = 1:numel(F), F(k) = op(F(k)); end`).
_arith_map(op, f::ChebFun) = op(f)
_arith_map(op, f::Quasimatrix) = Quasimatrix(ChebFun[op(c) for c in f.columns])

# MATLAB isnumeric for the second argument of arithmetic operators.
_arith_isnum(x) = x isa Number || x isa AbstractArray{<:Number}

# MATLAB isempty for any argument.
_arith_isempty(x::Nothing) = true
_arith_isempty(x) = isempty(x)

# A numeric operand of chebfun arithmetic as a MATLAB row vector (vectors
# are interpreted as rows; scalars stay scalars).
_arith_row(g::Number) = g
_arith_row(g::AbstractVector) = rowmat(collect(g))
_arith_row(g::AbstractMatrix) = (size(g, 1) == 1 || size(g, 2) == 1) ? rowmat(collect(g)) : Matrix(g)

# MATLAB `isscalar`.
_arith_isscalar(g::Number) = true
_arith_isscalar(g::AbstractArray) = length(g) == 1
_arith_scalar(g::Number) = g
_arith_scalar(g::AbstractArray) = first(g)

# MATLAB `pref` argument: [] / missing -> chebfunpref(); otherwise a copy
# (ChebfunPref is a reference type, MATLAB prefs have value semantics).
_arith_pref(p::Nothing) = chebfunpref()
_arith_pref(p::ChebfunPref) = chebfunpref(p)
_arith_pref(p::MStruct) = chebfunpref(p)
_arith_pref(p::AbstractArray) = isempty(p) ? chebfunpref() :
    cheb_error("CHEBFUN:CHEBFUN:arith:pref", "Invalid preference input.")
_arith_ispref(p) = p isa ChebfunPref || p isa MStruct

# MATLAB `feval(f, x)` / `feval(f, x, lr)` of a chebfun at a vector of points
# as a length(x) x m Matrix, whatever the orientation of f.
function _arith_fevalmat(f::ChebFun, x::AbstractVector, lr = nothing)
    v = lr === nothing ? feval(f, x) : feval(f, x, lr)
    v isa Number && return fill(v, 1, 1)
    v isa AbstractVector && return reshape(collect(v), :, 1)
    v = Matrix(v)
    if f.isTransposed && size(v, 1) != length(x)
        v = permutedims(v)
    end
    return v
end
