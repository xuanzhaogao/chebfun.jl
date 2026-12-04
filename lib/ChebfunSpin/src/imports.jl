import ChebfunCore: _isemptyval, and, cheb_error, cheb_warn, ChebfunError, coeffs2vals, feval,
    many, mcosh, mexp, mfft, mifft, mmax, mmaximum, mpower, mround, msqrt, MStruct, msum, mtanh,
    not, or, points, power, refine, rowmat, shallowcopy, times, toeplitz, trigpts, TrigTech,
    vals2coeffs, VecOp

import Chebfun1D: _subsref_chain, _subsref_subs, ChebFun, chebfun, domain,
    find, subsref

import ChebfunOperators: _blkdiag, _chebop_nargin, _chebop_withnargs, _ChebopVectorized,
    _ChebopVectorizedBody, append, ChebMatrix, chebmatrix, chebop, chebop_vectorizeOp, cheboppref, double,
    linop, matrix, numVars, outer, scale, trigspec, trigspec_diffmat

import ChebfunMultivariate: _c3meshgrid, _sa_meshgrid, biharm, biharmonic, chebfun2, ChebFun2, ChebFun2v,
    chebfun3, ChebFun3, ChebFun3v, coeffs2, lap, laplacian, randnfun2, SeparableApprox, solvepde,
    sphere

import ChebfunGeometries: randnfunsphere, rotate, spherefun, SphereFun, spherefun_sphharm,
    SphereFunv
