# Files of the chebfun "struct" group (DESIGN.md 1b): queries, transposes,
# column handling / quasimatrices, display, flips and miscellaneous @chebfun
# methods; the top-level quasimatrix, chebvar, isSubset, explain; and the
# @domain class.
include("struct/domain.jl")
include("struct/quasimatrix.jl")
include("struct/queries.jl")
include("struct/transpose.jl")
include("struct/columns.jl")
include("struct/display.jl")
include("struct/flip.jl")
include("struct/misc.jl")
include("struct/measure.jl")
include("struct/chebvar.jl")
include("struct/isSubset.jl")
include("struct/explain.jl")

export numel, numColumns, dimCheck, ishappy, issing, isdelta, isQuasi,
    isPeriodicTech, ctranspose, permute, extractColumns, assignColumns,
    mat2cell, num2cell, cheb2cell, cell2quasi, chebfun_cell2quasi, cheb2quasi,
    quasi2cheb, repmat, disp, dispData, fliplr, flipud, jump, removeDeltas,
    dirac, logical, deriv, why, chebtune, measure
export quasimatrix, chebvar, @chebvar, isSubset, explain
export Domain, domain_merge, domain_toDouble
# (Methods of @domain for these MATLAB names; the @chebfun methods are owned by
# other groups.)
export poly, polyfit, interp1, fred, volt
