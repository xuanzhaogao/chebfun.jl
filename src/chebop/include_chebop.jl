# Files of the chebop group of the chebop component (@chebop).  The @chebfun
# ODE/PDE methods of this group are in src/chebfun/ode/ (included from
# src/chebfun/include_ode.jl).
isfile(joinpath(@__DIR__, "..", "compat", "extra_chebop.jl")) &&
    include(joinpath("..", "compat", "extra_chebop.jl"))
include("chebop/chebop.jl")
include("chebop/parseBC.jl")
include("chebop/vectorizeOp.jl")
include("chebop/feval.jl")
include("chebop/subsref.jl")
include("chebop/linearize.jl")
include("chebop/arith.jl")
include("chebop/displayInfo.jl")
include("chebop/solvebvp.jl")
include("chebop/solveivp.jl")
include("chebop/eigs.jl")
include("chebop/followpath.jl")
include("chebop/krylov.jl")
include("chebop/display.jl")

export ChebOp, chebop, linearize, solvebvp, solvebvpLinear, numVars, nargin, islinear,
    hasbc, getBCType, determineDiscretization, parseBC, chebop_vectorizeOp,
    chebop_displayInfo, chebop_displayIVPinfo, ctranspose, mldivide, solveivp, eigs, eig,
    expm, matrix, null, svds, polyeigs, wronskian, deflate, followpath, gmres, pcg, minres,
    quiver, disp
