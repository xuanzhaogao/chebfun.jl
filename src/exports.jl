# Public API.  Components export their own names in their include.jl files
# (e.g. `export roots`); this file holds core exports.
export ChebFun, Quasimatrix, ChebTech, ChebTech1, ChebTech2, TrigTech, SingFun,
    OneFun, SmoothFun, Fun, ClassicFun, BndFun, UnbndFun, DeltaFun, Mapping,
    ChebfunPref, MStruct, ChebfunError, VecOp, ValsCoeffs
export chebfun, chebfunpref, chebfunpref_setDefaults, chebtech2, bndfun,
    feval, standardChop, bary, compose, domain, vscale, hscale
export times, rdivide, ldivide, power, plus, minus, uminus, mtimes
export cheb_error, cheb_warn, warning_off, warning_on, lastwarn
export use_fftw_library, fftw_library
export eye
