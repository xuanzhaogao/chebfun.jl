# Files of the chebfun2 component (@separableApprox, @chebfun2, @chebfun2v,
# @adchebfun2 and the chebfun2-related top-level functions).
include("constructor.jl")
include("separableApprox.jl")
include("arith.jl")
include("calculus.jl")
include("linalg.jl")
include("compose_chebfun.jl")
include("chebfun2.jl")
include("plotdata.jl")
include("roots.jl")
include("poisson.jl")
include("chebfun2v.jl")
include("contourc.jl")
include("chebfun2v_methods.jl")
include("chebfun2v_roots.jl")
include("adchebfun2.jl")

export SeparableApprox, ChebFun2, ChebFun2v, AdChebFun2
export chebfun2v
export chebfun2, chebpts2, chebfun2eps, cdr, fevalm, domainarea, pivots, sampleTest,
    singleSignTest, normalizeRowsAndCols, normalizePivots, uplus, ctranspose, mesh
export mldivide, mrdivide, minus
export sum2, integral2, integral, quad2d, dblquad, cumsum2, gradient, grad, laplacian, lap,
    biharmonic, biharm, mean2, std2, trace, surfacearea
export chebcoeffs2, coeffs2, chebpolyval2, chebfun2_coeffs2vals, chebfun2_vals2coeffs,
    chebfun2_paduaVals2coeffs, chebfun2_outerProduct, chebfun2_chebpts2, diffx, diffy,
    discriminant, jacobian, eig, poldec, fred, volt, pol2cart, sph2cart, sphere, ellipsoid,
    potential, sumdisk, isPeriodicTech
export rank, chol, flipdim, squeeze, max2, min2, minandmax2, minandmax2est, svdvals, median
export surfData, surfaceData, contourData, plotData, waterfallData, pivotplotData, plotcoeffs2Data
export chebfun2_poisson, randnfun2
