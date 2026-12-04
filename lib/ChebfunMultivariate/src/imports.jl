import ChebfunCore: hscale, _chebpts_scaleNodes, _evalpt, _evalpt_narrow, _isemptyval, _tofloat,
    _tofloatarr, and, applyelem, cell2mat, cheb2leg, cheb_error, cheb_warn, chebbroadcastable,
    chebcoeffs, chebfuneps, ChebfunPref, chebfunpref, chebfunpref_setDefaults, chebpts, chebpts3,
    ChebStyle, ChebTech1, chebtech2, ChebTech2, clenshaw, coeffs2vals, compose, ctranspose,
    diffmat, domainCheck, extractColumns, eye, feval, feval_mat, fliplr, flipud, floatmat, gt,
    happinessCheck, horzcat, innerProduct, isfield, ishappy, isPeriodicTech, ldivide, le,
    leg2cheb, linspace, lt, lval, macos, make, many, masin, mcosh, mexp, mfindmax, mfindmin,
    minandmax, minus, mldivide, mlog, mmax, mmaxdim, mmaximum, mmean, mmindim, mminimum, mnorm,
    mpower, mrdivide, mround, msinh, msortperm, msqrt, MStruct, msum, mtan, mtanh, mtimes, mtrue,
    munique, narrowreal, not, numel, or, paduapts, plus, points, poly, power, quad2d, rdivide,
    refine, restrict, roots, rot180, rowmat, rval, sample, sampleTest, shallowcopy, simplify,
    techPref, tensorGrid, times, trigpts, TrigTech, trigtech, uminus, uplus, vals2coeffs,
    ValsCoeffs, VecOp, vscale, warning_off

import Chebfun1D: _ChebfunStrOps, _mspline, _str2op_parse, _str2op_symvar!, _subsref_chain,
    _subsref_iscomposable, AbstractChebfun, BndFun, chebfun, ChebFun, chebfun2,
    chebfun2_outerProduct, chebfun_str2op, chebmatrix, chebpoly, createMap, disp, Domain, domain,
    find, fred, integral, interp1, isSubset, linop, mellipj, mellipke, normal, num2cell,
    numColumns, overlap, permute, quasi2cheb, Quasimatrix, quasimatrix, resetPointValues,
    splitting, subsasgn, subsref, vertcat, volt, why

import ChebfunOperators: _chebmatrix_is_multivariate, AbstractChebMatrix, append, chebop, deal, double, eig, inner, linearize,
    matrix, nargin, norms, numVars, ode45, odeset, outer, rhs, scale, seed, ultraS_convertmat,
    ultraS_diffmat, ultraS_multmat
