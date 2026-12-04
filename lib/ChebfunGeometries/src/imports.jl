import ChebfunCore: hscale, _tofloat, _tofloatarr, abstractQR, alias, and, angles, assignColumns,
    besselroots, cheb_error, cheb_warn, chebbroadcastable, chebfuneps, ChebfunPref, chebfunpref,
    chebpts, ChebStyle, chebtech2, ChebTech2, chebvals2legcoeffs, clenshaw, coeffs2vals, colmat,
    compose, ctranspose, diffmat, domainCheck, extractColumns, feval, feval_mat, fix, fliplr,
    flipud, happinessCheck, horner, horzcat, ldivide, legcoeffs2chebvals, legpts,
    legvals2chebvals, linspace, logical, make, many, masin, mcosh, mexp, mfft, mfindmax,
    mfindmin, mifft, minandmax, minus, mldivide, mlog, mmax, mmaximum, mmean, mnorm, mpower,
    mrdivide, mround, msinh, msortperm, msqrt, MStruct, msum, mtan, mtanh, mtimes, narrowreal,
    not, numel, or, plus, points, power, quad2d, rdivide, restrict, roots, rowmat, sample,
    sampleTest, shallowcopy, simplify, techPref, times, trigcoeffs, trigpts, TrigTech, trigtech,
    uminus, uplus, vals2coeffs, ValsCoeffs, VecOp, vscale

import Chebfun1D: Fun, _ChebfunStrOps, _str2op_parse, _str2op_symvar!, _subsref_chain,
    _subsref_iscolon, _subsref_subs, atan2, BndFun, chebfun, ChebFun, chebfun2, createMap, disp,
    domain, Domain, find, integral, isSubset, measure, normal, numColumns, quasimatrix,
    randnfun, splitting, subsref, vertcat

import ChebfunOperators: AbstractChebMatrix, deal, double, inner, matrix, nargin, numVars, outer,
    partition, rhs, scale, trigspec_diffmat, trigspec_multmat, ultraS, ultraS_convertmat,
    ultraS_diffmat, ultraS_multmat

import ChebfunMultivariate: _chebfun2_evaluate, _chebfun2_isdouble, _chebfun2_myind2sub,
    _chebfun3_isSphereFunv, _sa_applyop, _sa_asmat, _sa_diagm, _sa_evalarrays, _sa_evalscalar,
    _sa_fevalop, _sa_fevalshape, _sa_fminsearch, _sa_halton, _sa_iscolon, _sa_iscomposable,
    _sa_isemptyarg, _sa_isnumericarg, _sa_isstr, _sa_jacnorm, _sa_maxabs, _sa_meshgrid,
    _sa_nargin1, _sa_pivlocs, _sa_pivvec, _sa_streq, _sa_svd, _sa_tochebfun, _sa_tocol,
    _sa_tonummat, AdChebFun2, biharm, biharmonic, cdr, chebcoeffs2, ChebFun2, chebfun2eps,
    ChebFun2v, chebfun3, ChebFun3, chebfun3eps, ChebFun3v, chebop2_bartelsStewart, chol, coeffs2,
    coeffs3, cumsum2, curl, diffx, diffy, divergence, divgrad, domainarea, fevalm, flipdim, grad,
    gradient, integral2, jacobian, lap, laplacian, max2, max3, mean2, mean3, min2, min3,
    minandmax2, minandmax2est, NumVec, pivots, randnfun2, root, SeparableApprox, set, sphere,
    sum2, sum3, trace
