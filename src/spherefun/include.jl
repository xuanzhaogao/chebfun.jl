# Files of the spherefun component (@spherefun, @spherefunv and the top-level
# randnfunsphere).
include("constructor.jl")
include("spherefun.jl")
include("arith.jl")
include("calculus.jl")
include("solvers.jl")
include("plotdata.jl")
include("spherefunv.jl")
include("spherefunv_methods.jl")
include("parula.jl")
include("graphics.jl")

export SphereFun, SphereFunv
export spherefun, spherefunv, randnfunsphere
export spherefun_poisson, spherefun_helmholtz, spherefun_coeffs2spherefun,
    spherefun_coeffs2vals, spherefun_vals2coeffs, spherefun_sphf2cartf, spherefun_sphharm
export iscolat, projectOntoBMCI, extractPole, partition, combine, BMCsvd, gaussfilt,
    rotate, fastSphereEval
export contour3Data, spherefun_plotEarth, plotEarth
