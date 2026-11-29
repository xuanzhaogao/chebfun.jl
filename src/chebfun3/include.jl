# Files of the chebfun3 component (@chebfun3, @chebfun3v, @chebfun3t and the
# top-level chebfun3eps).  Types are in types.jl (included earlier).
include("static.jl")
include("mt19937.jl")
include("constructor.jl")
include("feval.jl")
include("arith.jl")
include("calculus.jl")
include("misc.jl")
include("chebfun3v.jl")
include("chebfun3t.jl")
include("plotdata.jl")

# Eager broadcasting (MATLAB .* ./ .^ etc.) for chebfun3 objects.
chebbroadcastable(::Type{ChebFun3}) = true
Base.BroadcastStyle(::Type{ChebFun3}) = ChebStyle()
Base.broadcastable(f::ChebFun3) = f

export ChebFun3, ChebFun3v, ChebFun3t
export chebfun3, chebfun3v, chebfun3t, chebfun3eps
export txm, unfold, fold, chebfun3_outerProd, chebfun3_myind2sub, chebfun3_discreteHOSVD
export fevalt, chebpolyval3, tucker, domainvolume, ndf, squeeze, permute, isPeriodicTech,
    hosvd, chebcoeffs3, coeffs3, sum2, sum3, integral, integral2, integral3, cumsum2,
    cumsum3, diffx, diffy, diffz, mean2, mean3, std2, std3, gradient, grad, normal,
    jacobian, laplacian, lap, biharmonic, biharm, max2, min2, max3, min3, minandmax3,
    minandmax3est, root, curl, divergence, divgrad, vertscale, quiver3Data, uplus, mrdivide,
    mldivide, outerProd
export plotData, sliceData, isosurfaceData, scanData, surfData, coreplotData, plotcoeffsData
