# Files of the ballfun component (@ballfun, @ballfunv).
include("transforms.jl")
include("constructor.jl")
include("feval.jl")
include("arith.jl")
include("calculus.jl")
include("helmholtz.jl")
include("misc.jl")
include("ballfunv.jl")
include("ptdecomposition.jl")
include("plotdata.jl")
include("plotting.jl")
include("recipes.jl")

export BallFun, BallFunv, ballfun, ballfunv
export coeffs3, fevalm, sum2, sum3, integral, mean2, mean3, gradient, grad, laplacian, lap,
    helmholtz, poisson, rotate, ballfun_solharm, projectOntoBMCIII, scan, diskfun, spherefun
export curl, divergence, cross, dot, ballfunv_PT2ballfunv, PTdecomposition,
    HelmholtzDecomposition
export plotData, surfData, sliceData, plotcoeffsData, quiverData, quiver3Data
