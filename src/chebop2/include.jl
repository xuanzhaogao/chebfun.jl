# Files of the chebop2 component (@chebop2).
include("../compat/extra_chebop2.jl")
include("chebop2.jl")
include("arith.jl")
include("solvers.jl")
include("bc.jl")
include("discretize.jl")
include("separableFormat.jl")
include("solve.jl")

export ChebOp2, chebop2, solvepde, set
export chebop2_adi, chebop2_fadi, chebop2_adiShifts, chebop2_bartelsStewart,
    chebop2_constructBC, chebop2_recoverCoeffs, chebop2_checkBC, chebop2_discretize,
    chebop2_createBC, chebop2_denseSolve, chebop2_separableFormat, chebop2_setupLaplace,
    chebop2_laplace, chebop2_truncate
