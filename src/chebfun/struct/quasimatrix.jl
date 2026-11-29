# Quasimatrices (MATLAB arrays of CHEBFUN objects) and the top-level
# QUASIMATRIX constructor (chebfun/quasimatrix.m).
#
# MATLAB semantics: a chebfun "array" F with numel(F) > 1 is a quasimatrix; a
# 1x1 chebfun array is just a chebfun.  In Julia a quasimatrix is a
# `Quasimatrix` (columns::Vector{ChebFun}, each column a scalar-valued ChebFun;
# for a row quasimatrix every column is a row ChebFun).  Code that builds a
# chebfun array from a list of columns must use `_quasimatrix_new(cols)`, which
# returns a ChebFun when there is exactly one column (and an empty ChebFun for
# none), so that `numel(F) > 1` holds for every `Quasimatrix`.

"""
    numel(F)

MATLAB `numel` of a chebfun array: 1 for a `ChebFun` (also an empty or
array-valued one), the number of columns for a `Quasimatrix`.
"""
numel(f::ChebFun) = 1
numel(F::Quasimatrix) = length(F.columns)

"""
    _quasimatrix_new(cols)

Build the MATLAB chebfun array with the given columns (MATLAB `G(k) = F{k}`):
an empty ChebFun for no columns, the ChebFun itself for one column, and a
`Quasimatrix` otherwise.
"""
function _quasimatrix_new(cols)
    n = length(cols)
    n == 0 && return ChebFun()
    n == 1 && return cols[1]::ChebFun
    return Quasimatrix(convert(Vector{ChebFun}, collect(cols)))
end

"""
    _quasimatrix_cols(F)

The elements `F(1), ..., F(numel(F))` of the chebfun array `F` (as a
`Vector{ChebFun}`).
"""
_quasimatrix_cols(f::ChebFun) = ChebFun[f]
_quasimatrix_cols(F::Quasimatrix) = F.columns

"""
    _quasimatrix_col(F, k)

The element `F(k)` of the chebfun array `F`.
"""
_quasimatrix_col(f::ChebFun, k::Integer) =
    k == 1 ? f : throw(BoundsError(f, k))
_quasimatrix_col(F::Quasimatrix, k::Integer) = F.columns[k]

"""
    G = quasimatrix(op, ...)
    G = quasimatrix([F1, F2, F3, ...])

Port of chebfun/quasimatrix.m.  `quasimatrix(op, ...)` constructs a
quasimatrix representation of `chebfun(op, ...)`;
`quasimatrix([F1, F2, ...])` (MATLAB cell `{F1, F2, ...}`, a vector or tuple
whose entries are ChebFuns or numbers) constructs a quasimatrix from the
given columns.

In Chebfun the term "quasimatrix" describes an array of CHEBFUN objects, as
opposed to an "array-valued" CHEBFUN (a single CHEBFUN with several columns
that all share the same breakpoints and discretization sizes).  Use
`isQuasi(F)` to test for a quasimatrix, `numColumns(F)` for the number of
columns of either kind, and `cheb2quasi` / `quasi2cheb` to convert between
the two representations.  `size(F)` is the same for both.

Examples:

    f = chebfun(x -> [sin(x), abs(x)], "splitting", "on"); isQuasi(f)     # false
    f = quasimatrix(x -> [sin(x), abs(x)], "splitting", "on"); isQuasi(f) # true
"""
function quasimatrix(F, varargin...; kw...)
    if (F isa AbstractArray || F isa Tuple) && any(f -> f isa AbstractChebfun, F)
        # Construct from a cell of CHEBFUNs.
        return chebfun_cell2quasi(F)
    end
    if !(F isa AbstractChebfun)
        # Create a CHEBFUN:
        F = chebfun(F, varargin...; kw...)
    end
    # Convert to a quasimatrix:
    return cheb2quasi(F)
end
