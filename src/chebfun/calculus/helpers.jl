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

# MATLAB `[out{:}]` for a cell of chebfuns: a single ChebFun stays itself,
# several are concatenated with horzcat (owned by the core group).
_calc_join(cols::AbstractVector) = length(cols) == 1 ? cols[1] : hcat(cols...)

# MATLAB vscale(F) of a chebfun is a scalar (max over all columns).
_calc_vscale(f) = (v = vscale(f); v isa Number ? v : mmaximum(vec(v)))

# MATLAB string flags.
_calc_isstr(s) = s isa AbstractString || s isa Symbol
_calc_str(s) = lowercase(String(s))
