# Private helpers of the chebfun calculus group.

# MATLAB `F(k), k = 1:numel(F)` for a chebfun array: the columns of a
# Quasimatrix, or the ChebFun itself.
_calc_cols(F::ChebFun) = ChebFun[F]
_calc_cols(F::Quasimatrix) = F.columns
_calc_numel(F::ChebFun) = 1
_calc_numel(F::Quasimatrix) = length(F.columns)
_calc_first(F::ChebFun) = F
_calc_first(F::Quasimatrix) = F.columns[1]
_calc_isempty(F::ChebFun) = isempty(F)
_calc_isempty(F::Quasimatrix) = isempty(F.columns) || all(isempty, F.columns)

# MATLAB vscale(F) of a chebfun is a scalar (max over all columns).
_calc_vscale(f) = (v = vscale(f); v isa Number ? v : mmaximum(vec(v)))

# MATLAB string flags.
_calc_isstr(s) = s isa AbstractString || s isa Symbol
_calc_str(s) = lowercase(String(s))

# MATLAB data as an n x m matrix: a vector becomes a column, a matrix is kept
# (unlike `colmat`, which flattens a matrix into one column).
_calc_colmat(x::AbstractVector) = reshape(x, :, 1)
_calc_colmat(x::AbstractMatrix) = x
_calc_colmat(x::Number) = fill(x, 1, 1)
