# Numerical functions in the MATLAB +cheb package.
module cheb

import ..Chebfun
using ..Chebfun: MStruct, _mgt, assignColumns, ballfun, ballfun_solharm, besselroots,
    cheb2quasi, cheb_error, cheb_warn, chebfun, chebfun2, chebfun3, chebmatrix, chebpoly,
    conv, diskfun, diskfun_poisson, domain, helmholtz, legpoly, mcosh, merf, mexp,
    mgamma, mhypot, mifft, mlog, mmax, mpower, mround, msinh, msqrt, msum, mtanh, narrowreal,
    rowmat, simplify, trigcoeffs, trigpts
using LinearAlgebra: I, det, dot, eigvals, ishermitian, norm, svdvals
using Random: randn
using SpecialFunctions: airyai, besselj

include("coordinates.jl")
include("bernoulli.jl")
include("bspline.jl")
include("normal2.jl")
include("revolution.jl")
include("gallery.jl")
include("gallerytrig.jl")
include("gallery2.jl")
include("gallery3.jl")
include("gallerydisk.jl")
include("galleryball.jl")
include("gallerysphere.jl")
include("choreo.jl")
include("choreosphere.jl")

end # module cheb

export cheb
