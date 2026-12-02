include("preferences.jl")
include("spinoperator.jl")
include("operators.jl")
include("discretize.jl")
include("schemes.jl")
include("expinteg_coeffs.jl")
include("solvepde.jl")
include("entrypoints.jl")

export SpinOperator, SpinOp, SpinOp2, SpinOp3, SpinOpSphere
export spinop, spinop2, spinop3, spinopsphere
export SpinPreference, SpinPref, SpinPref2, SpinPref3, SpinPrefSphere
export spinpref, spinpref2, spinpref3, spinprefsphere
export SpinScheme, ExpInteg, Imex, expinteg, imex
export spin, spin2, spin3, spinsphere, spincomp, solvepde
export discretize, getDealiasingIndexes, getChebfunType, getCoeffs2ValsTransform
export getVals2CoeffsTransform, getDimension, getGrid, getPreference, isDiag
export reshapeData, reshapeGrid, computeLR, computeCoeffs, oneStep, startMultistep
export expinteg_phiFun, expinteg_phiEval, expinteg_psiEval, expinteg_gammaFun, expinteg_gammaEval
export triharm, triharmonic, quadharm, quadharmonic, quintharm, quintharmonic
