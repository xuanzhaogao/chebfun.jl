# NOTES: chebfun2 component

Port of @separableApprox, @chebfun2, @chebfun2v, @adchebfun2 and the
chebfun2-related top-level functions (chebpts2, chebfun2eps, randnfun2) to
`src/chebfun2/`, with the tests of tests/chebfun2, tests/chebfun2v and
tests/misc/test_randnfun2.

## Files

| file | contents |
|------|----------|
| types.jl | `abstract type SeparableApprox`, `ChebFun2 <: SeparableApprox` (cols, rows, pivotValues, pivotLocations, domain), `ChebFun2v` (components, nComponents, isTransposed), `AdChebFun2` (func, jacobian, domain) |
| constructor.jl | @chebfun2/chebfun2.m + constructor.m: `chebfun2(...)` with all options (domain, [a b],[c d], fixed rank K, fixed lengths [M N], numeric data, "coeffs"/"coeffsx"/"coeffsy", "equi"/"equix"/"equiy", "trig"/"periodic"(+x/y), "padua", "eps", "vectorize", pref or (prefx, prefy), strings); completeACA, getTol, gridRefine, points2D, fixTheRank, vectorCheck, str2op |
| separableApprox.jl | isempty, length (rank; `length(f; nargout=2)` = MATLAB [m,n]=length), size, domainCheck, domainarea, isreal, isequal, iszero, cdr, feval (numbers, vectors, meshgrids, transposed meshgrids, general matrices, f(:,y), f(x,:), tensors), fevalm, call syntax / subsref ("()", ".", "{}", MStruct), end (lastindex), get, vscale, simplify (incl. "rank"), sampleTest (+halton), singleSignTest, pivots, transpose/ctranspose, uminus/uplus, horzcat (error), mesh (error), normalizeRowsAndCols, normalizePivots |
| arith.jl | @chebfun2/compose.m, plus (compression plus by QR+SVD), minus, times (rank-1 fast path), mtimes (scalar, chebfun, chebfun2 integral operator, chebfun2v), rdivide, ldivide, mldivide, mrdivide, power, abs, sqrt, log, exp, sin, cos, tan, tand, sinh, cosh, tanh, real, imag, conj, complex; eager broadcasting hooks |
| compose_chebfun.jl | the CHEBFUN2/CHEBFUN2V branches of @chebfun/compose.m (`compose(f::ChebFun, op::ChebFun2/ChebFun2v)`, i.e. chebfun `f(G)`, `G(f)`); `_subsref_iscomposable` hooks |
| calculus.jl | sum(f, dim), sum2, integral2 (incl. subrectangle and Green's theorem for a closed complex curve), integral (incl. line integrals), quad2d, dblquad, cumsum, cumsum2, cumprod, prod, diff (incl. diff(f,[nx ny])), gradient, grad, laplacian, lap, biharmonic, biharm, mean, mean2, std, std2, median, diag, trace, surfacearea |
| linalg.jl | svd (`svd(f; nargout=3)`, `svdvals(f)`), rank, qr, lu (incl. thresh), chol (incl. "lower"), norm ("fro", 2/"op", "nuc", Inf/"max", even p), restrict (rectangle, point, lines, chebfun curve), fliplr, flipud, flipdim, squeeze, max/min (along a direction), max2, min2, minandmax2, minandmax2est, `_sa_fminsearch` (Nelder-Mead) |
| chebfun2.jl | chebpts2 (`chebpts2`, `chebfun2_chebpts2`), chebfun2eps, chebcoeffs2, coeffs2, chebpolyval2, `chebfun2_coeffs2vals`, `chebfun2_vals2coeffs`, sample, isPeriodicTech, diffx, diffy, discriminant, jacobian, eig, poldec, fred, volt, `chebfun2_outerProduct` (the hook of chebfun mtimes col*row and kron), `chebfun2_paduaVals2coeffs`, pol2cart, sph2cart, sphere, ellipsoid, potential, sumdisk, show (disp/display) |
| plotdata.jl | plot DATA (no graphics): surfData, surfaceData, contourData (contour/contourf/contour3), plotData (pivot plot / surface / phase portrait), waterfallData, pivotplotData, plotcoeffs2Data, quiverData/quiver3Data for SEPARABLEAPPROX arguments |
| roots.jl | @separableApprox/roots.m: zero contours (rank-1 case, real case via contourc + spline + Newton, complex case) and `roots(f, g, ...)` |
| poisson.jl | `chebfun2_poisson` (@chebfun2/poisson.m, incl. the ultraspherical conversion matrices) and top-level `randnfun2` |
| chebfun2v.jl | @chebfun2v/chebfun2v.m constructor `chebfun2v(...)`, @separableApprox/vertcat.m (`[f; g]`), isempty, show |
| contourc.jl, chebfun2v_methods.jl, chebfun2v_roots.jl, adchebfun2.jl | @chebfun2v methods, CHEBFUN2V roots (Bezout resultant + marching squares), clean-room contourc, @adchebfun2 (ported by the helper agent; see below) |

Static methods are named `chebfun2_<meth>` (`chebfun2_coeffs2vals`,
`chebfun2_vals2coeffs`, `chebfun2_paduaVals2coeffs`, `chebfun2_outerProduct`,
`chebfun2_chebpts2`, `chebfun2_poisson`; CHEBFUN2V: `chebfun2v_coeffs2vals`,
`chebfun2v_vals2coeffs`, `chebfun2v_coeffs2chebfun2v`).

## Agreement with MATLAB

tools/compare/cases_chebfun2.jl (23 cases: ranks, slice lengths, pivot values
and locations, sum2, values on grids, svd, norms, coefficients, trig, diff,
sum, times, plus, minandmax2, equi, coeffs, fixed rank, zero-contour length)
agrees with MATLAB R2025a + Chebfun to 1e-13 relative, with pivot locations,
ranks and lengths identical, except one case where a slice length differs
by 2 (`1/(1+25(x^2+y^2))`: 187 vs 185 coefficients).  With
`CHEBFUN_FFTW_LIBRARY` set to MATLAB's FFTW the lengths agree there too (the
known FFTW 3.3.8 vs 3.3.11 noise difference that also affects trigtech).

## Tests

test/chebfun2 (75 files): 577 passed, 14 broken, 0 failed (fresh julia,
`julia --project=. test/chebfun2/runtests.jl`, on main 87f9172 with
chebfun3, linop and chebop-ad merged; all three suites together: 832 passed,
16 broken, 0 failed in about 6 min including compilation).
Broken checks (causes outside this component):

* test_poisson (9): needs chebop2: `chebop2_setupLaplace` and `mldivide`
  of a chebop2 (adaptive cases), `chebop2_adiShifts`, `chebop2_adi`,
  `chebop2_fadi`, `chebop2_bartelsStewart` (fixed-size cases).  The
  chebfun2 side (poisson.jl, coefficient conversions) is ported.
* test_subsref (3): compositions with spherefun, diskfun, diskfunv: need
  those components (add `_sa_iscomposable(::SphereFun) = true` etc.; the
  CHEBFUN3/CHEBFUN3V hooks are in compose_chebfun.jl).
* test_guide (2): `quad2d` of a plain function handle is MATLAB's built-in
  adaptive cubature (not Chebfun), not ported; the comparisons with it are
  marked broken, the chebfun2 parts pass.

tests/misc/test_randnfun2 -> test/misc/test_randnfun2.jl: 12 passed.

test/chebfun2v (40 files): 243 passed, 2 broken, 0 failed.  Broken checks
(guarded with `isdefined`, so they switch on when the types exist):
test_subsref (2): needs spherefun (`spherefun`, `spherefunv`) and diskfun
(`diskfun`, `diskfunv`).

Outside this component: test/chebfun/test_compose_chebfuns.jl pass(28)
(periodic chebfun composed with a CHEBFUN3, error 3.4e-15 vs 10*eps) is
`compose(f::AbstractChebfun, op::ChebFun3)` in src/chebfun3/arith.jl.

## CHEBFUN2V, roots, contourc, ADCHEBFUN2 (ported by the helper agent)

* chebfun2v_methods.jl: all @chebfun2v methods (arithmetic and operators,
  compose, conj/real/imag/isreal, cross, dot, curl, divergence/div, divgrad,
  diff/diffx/diffy, jacobian, laplacian, line integral, norm, normal,
  feval/`F(x,y)`/`F(k)`/`F[k]`/subsref, get, size, horzcat (error),
  vertcat, transpose/ctranspose, coeffs2, vscale, isPeriodicTech,
  minandmax2est, statics `chebfun2v_coeffs2vals`, `chebfun2v_vals2coeffs`,
  `chebfun2v_coeffs2chebfun2v`, `ode45(F, tspan, y0, ...; nargout)` (via
  src/odesolvers), plot data `quiverData`, `quiver3Data`, `surfData`).
* chebfun2v_roots.jl: complete port of @chebfun2v/roots.m (Bezout resultant
  with subdivision, univariate Chebyshev rootfinders, generalized
  eigenproblems, Newton update (off by default as in MATLAB), marching squares
  with Schwarz's `intersections`, BSD notice kept).  Checked against MATLAB:
  identical root counts on 23 resultant and 15 marching-squares problems,
  roots within ~3e-15 (1e-9 to 2e-8 at ill-conditioned double roots, where
  MATLAB is equally inaccurate).
* contourc.jl: clean-room marching squares for MATLAB's built-in `contourc`
  (contour-matrix format; open lines then closed loops; saddles by corner
  average).  On 6 test cases (incl. the 500x500 grid of roots.m) curve counts,
  point counts and open/closed status equal MATLAB's and all points agree to
  2e-15.
* adchebfun2.jl: the @adchebfun2 constructor and methods (plot skipped);
  jacobians of 7 operator expressions equal MATLAB's.
* Deviations: where MATLAB code errors on an evident typo the intent is
  ported (`F .\ double`, `quiver3(zz, F)`, compose with empty input,
  adchebfun2 cos/sin multiplying a chebfun2 by a cell array); `roots` with no
  roots returns a 0 x 2 matrix; in test_coeffs_vals MATLAB stores the error
  itself in `pass(j)` for the last two checks, the port tests `err < tol`.

## Needed from other components

* chebop2: `chebop2_setupLaplace(dom)` returning a chebop2 with fields
  `bc, lbc, rbc, dbc, ubc` and `mldivide(N, f)`; static solvers
  `chebop2_bartelsStewart(A, B, C, D, E, xsplit, ysplit)`,
  `chebop2_adiShifts(a, b, c, d, tol) -> (p, q)`,
  `chebop2_adi(A, B, F, p, q)`, `chebop2_fadi(A, B, M, N, p, q) -> (U, D, V)`
  (MATLAB-mirroring signatures, called from `chebfun2_poisson`).
* chebfun3 / spherefun / diskfun: `f(G)` and `f(G1, G2)` for those objects
  dispatch through `_sa_iscomposable(x)` (add `_sa_iscomposable(::ChebFun3) =
  true` etc. together with `compose(x, f::ChebFun2)`).
* outerProd.m (top level) builds a CHEBFUN3: belongs to chebfun3, not ported
  here.
* plotting: the graphical methods (plot, surf, surface, contour, contourf,
  contour3, waterfall, pivotplot, plotcoeffs, plotcoeffs2, chebpolyplot,
  chebpolyplot2, quiver, quiver3, explain (a movie of the constructor)) are
  only ported as data functions (see plotdata.jl); recipes can use them.

## Deviations from MATLAB and why

* Function handles: Julia functions are evaluated pointwise (DESIGN 4), so
  the 'vectorize' flag is a no-op for them and `vectorCheck` only checks
  `VecOp`s.  Internal handles that MATLAB evaluates on whole matrices (compose,
  plus with a scalar, diag, ...) are `VecOp`s so that the meshgrid fast path
  of feval is used, as in MATLAB.  A function with one argument (`z -> ...`)
  is a function of x + iy (MATLAB nargin(op) == 1).
* minandmax2 (rank > 1): MATLAB first tries FMINCON (Optimization Toolbox)
  and falls back to FMINSEARCH on the unconstrained problem x = For(sin(z)).
  The port uses the fallback branch, with FMINSEARCH implemented from the
  published Nelder-Mead algorithm (Lagarias, Reeds, Wright & Wright, SIAM J.
  Optim. 1998; coefficients 1, 2, 1/2, 1/2, 5% initial simplex, TolX = TolFun
  = eps, 200n iterations).  test_optimization passes at 1000*eps.
* roots (zero contours): MATLAB's built-in `contourc` is replaced by a
  clean-room marching-squares implementation (contourc.jl); `interp1(...,
  'spline')` uses the not-a-knot spline `_mspline` of src/compat.
* `length(f)` of an empty object is 0 (MATLAB []); `feval` returns a number
  for scalar inputs and a Vector for Vector inputs (MATLAB column shapes for
  n x 1 matrices).
* `f^p` is defined as the elementwise power (MATLAB has no mpower for
  SEPARABLEAPPROX objects).
* `max(f, [], dim)` / `min(f, [], dim)` take `[]` or `nothing` as placeholder.
* @chebfun2/discriminant.m's bordered-Hessian branch overwrites `fyy` before
  using it (it errors in MATLAB); ported as is (it errors too).
* @chebfun2/sumdisk.m's branch nRow > 1, nCol == 1 assigns `CoeffsDiag2`
  instead of `CoeffsDiagm2` (MATLAB then errors on an undefined variable);
  the port initialises `CoeffsDiagm2 = 0` there.
* test_plus pass(5) (length of f+f for cos(xy)) is overwritten in the MATLAB
  test and MATLAB itself gives 6 < 7 there; the port checks `<=`.
* test_sumdisk checks `err < tol*vscale` without abs, exactly as MATLAB does
  (abs of the logical).
