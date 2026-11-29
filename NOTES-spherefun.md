# NOTES: spherefun component

Port of @spherefun, @spherefunv and the top-level randnfunsphere to
`src/spherefun/`, with the tests of tests/spherefun (41 files),
tests/spherefunv (23 files) and tests/misc/test_randnfunsphere.m.
dfsroot.m / dfstest.m (top level) are the test runner of the original
stand-alone DFS package (`which('dfsroot')` + cd + feval of test files); they
are MATLAB infrastructure, not ported (test/runtests.jl plays their role).

## Files

| file | contents |
|------|----------|
| types.jl | `SphereFun <: SeparableApprox` (cols, rows, pivotValues, pivotLocations, domain, idxPlus, idxMinus, nonZeroPoles; field assignment normalises like ChebFun2: `f.idxPlus = 1:3`, `f.cols = []` (empty CHEBFUN), `f.nonZeroPoles = 0`), `SphereFunv` (components, isTransposed) |
| constructor.jl | @spherefun/spherefun.m + constructor.m: `spherefun(...)` with all options (functions of (x,y,z) or (lambda,theta), VecOp, numbers, sample matrices, `"coeffs"`, fixed rank K, fixed lengths [m n], domain, `"eps"`, `"vectorize"`, pref, strings); PhaseOne (BMC Gaussian elimination with 2x2 pivots and pole removal), PhaseTwo, getPoints, getTol, adjustPivotLocations, checkPole, parseInputs, fixTheRank, vectorCheck, str2op |
| spherefun.jl | get, iscolat, domainarea, feval (spherical and Cartesian coordinates, incl. all `:` slice forms), call syntax / subsref, sample, sampleTest, coeffs2, statics `spherefun_coeffs2vals`, `spherefun_vals2coeffs`, `spherefun_coeffs2spherefun`, `spherefun_sphf2cartf` (also `coeffs2vals(SphereFun, ...)`, `vals2coeffs(SphereFun, ...)`), projectOntoBMCI, extractPole, partition, combine, disp/show, vertcat (`[f; g; h]` is a SPHEREFUNV), conj, and the unsupported methods (cumsum, cumsum2, cumprod, lu, restrict, complex, quiver3 raise MATLAB's errors) |
| arith.jl | plus (structure-preserving addition of the plus/minus parts and the pole terms, addPoles), times (rank-1 fast path with parity bookkeeping), compose (function of one/two variables, CHEBFUN with 1 or 3 columns, CHEBFUN2, CHEBFUN2V), compose(number, op, f) |
| calculus.jl | sum (dim 1, 2), sum2, integral, integral2, mean, diff (tangential x/y/z derivatives in coefficient space), laplacian/lap, biharm/biharmonic, gradient/grad, curl, norm (2/fro, Inf/max with location, even p), svd/svdvals (weighted QR with legpts on [0, pi]), BMCsvd, minandmax2 |
| solvers.jl | `spherefun_poisson`, `spherefun_helmholtz`, gaussfilt, `spherefun_sphharm`, rotate, fastSphereEval (2D NUFFT), roots (zero contours on the sphere), randnfunsphere (with a clean-room `legendre(n, x, 'norm')`) |
| plotdata.jl | plot DATA (no graphics): surfData (sphere, "bumpy", map projections equirectangular/hammer/albers/eckert2/winkel3/mercator/sinusoidal, "grid"), plotData (pivot plot on the sphere with the circles through the pivots, "zebra"), contourData, contour3Data, plotcoeffs2Data, quiverData(fx, fy, fz) |
| spherefunv.jl, spherefunv_methods.jl | @spherefunv (see below) |

Inherited methods (abs, sqrt, log, exp, sin, cos, tan, tand, sinh, cosh,
tanh, real, imag, minus, mtimes, rdivide, ldivide, mrdivide, mldivide, power,
uminus, uplus, transpose, ctranspose, cdr, isempty, isequal, isreal, iszero,
length, size, vscale, simplify, singleSignTest, pivots, rank, qr, chol,
diag, trace, flipud/fliplr/flipdim, squeeze, max/min/max2/min2,
minandmax2est, mean2, std2, median, surfacearea, normalizePivots,
normalizeRowsAndCols, fevalm, ...) are the SEPARABLEAPPROX methods of
src/chebfun2, which call the SPHEREFUN overloads (compose, plus, times,
sample, sum2, ...) by dispatch, exactly as MATLAB's `foo@separableApprox`.

## Agreement with MATLAB

tools/compare/cases_spherefun.jl (35 cases: ranks, slice lengths, pivot
values and locations, parity indices, sum2, values on grids and in
Cartesian coordinates, coeffs2, sample, diff x/y/z, sum (both dims), svd,
BMCsvd, norms, plus, times, exp, sphharm, minandmax2, Poisson, Helmholtz,
rotate (nufft and feval), construction from values / coefficients / fixed
rank / fixed lengths, number of zero contours) agrees with MATLAB R2025a +
Chebfun: ranks, lengths, parity indices and pivot locations identical,
pivot values and integrals mostly bit-identical, values to <= 4e-16
relative.  Two expected differences:

* laplacian of exp(x z): rank 13 vs MATLAB 12 (same lengths, values agree
  to 1e-14).  The laplacian is reconstructed from samples of the second
  derivatives and the last pivot is at the noise level (1.6e-13 vs a
  tolerance of 6.9e-14); the samples differ in the last bits because Julia's
  `sin`/`cos` (used to map (lambda, theta) to (x, y, z)) are not MATLAB's
  (DESIGN pitfall 28).  With values given directly (no sin/cos) and
  `CHEBFUN_FFTW_LIBRARY` set to MATLAB's FFTW, the constructor (both phases,
  the chebfun construction and the BMC projection) reproduces MATLAB bit for
  bit (checked on a 9 x 12 sample matrix: all coefficients and pivots).
* minandmax2: MATLAB uses FMINCON (the Optimization Toolbox is installed);
  the port uses MATLAB's documented fallback FMINSEARCH (Nelder-Mead, see
  NOTES-chebfun2.md).  For cos(pi x)cos(pi y) MATLAB returns min
  -0.99999999999870 (FMINCON stops early), the port -1.0000000000000004.

## Tests

test/spherefun (41 files): all checks pass (see the final run below).
The solver tests (Poisson 6, HelmholtzSolver 40, gaussfilt 6) need linop's
`trigspec_diffmat` / `trigspec_multmat`; they are guarded with
`isdefined(Chebfun, :trigspec_diffmat)` (then @test_broken) and pass since
linop is merged.  Plot tests (contour3, plotting) check the plot data
(MATLAB checks that the graphics commands run and the axis limits).

tests/misc/test_randnfunsphere -> test/misc/test_randnfunsphere.jl: 5 passed.

## Needed from / notes for other components

* chebfun2 (integrator): test/chebfun2/test_subsref.jl pass(25) is a
  placeholder `@test_broken false  # needs spherefun`; the MATLAB check
  (`g = chebfun2(@(x,y) x + y, [-2 2 -2 2]); h = g(spherefun(@(x,y,z) x+y+z));
  norm(h - f) < tol`) now passes (error 0.0) and can be ported.
  test/chebfun2v/test_subsref.jl: the SPHEREFUN check (17) runs and passes;
  that file currently errors in its CHEBFUN3 part (`G(f)` with a CHEBFUN3:
  `_sa_iscomposable(::ChebFun3)` is not defined by chebfun3).
* plotting: graphics (surf, plot, contour, contour3, quiver, plotEarth) are
  ported as data functions only.  plotEarth is not ported: it loads
  CoastData.mat (a MATLAB binary data file, presumably derived from MATLAB's
  coast data); reading it would need MAT.jl.

## Deviations from MATLAB and why

* Function handles are evaluated pointwise (DESIGN 4); `"vectorize"` is a
  no-op for them and vectorCheck only checks VecOps.  The constant-function
  check of the constructor (`numel(op(ll,tt)) == 1`) only applies to VecOps.
  Internal handles that MATLAB evaluates on matrices (compose, the promoted
  constants, the slices of feval with `:`) are VecOps.
* `nargin(op)` of a Julia function is taken from its methods
  (`_spherefun_nargin`); compose does not check NARGIN(OP) (it uses the
  number of arguments given, as the chebfun2 port).
* minandmax2: FMINSEARCH path only (see above).
* MATLAB's built-ins used by Chebfun are clean-room: `cart2sph`/`sph2cart`
  (atan2/hypot from the documentation), `legendre(n, x, 'norm')` (standard
  normalized recurrences; MATLAB's version is not used bit for bit, the
  random coefficients differ anyway), `rescale`, `unique(...,'rows')`;
  contour lines use the clean-room contourc of chebfun2.  For contourData
  without levels the port uses 10 equally spaced levels (MATLAB's automatic
  "nice" level choice is undocumented).
* rotate with 2 or 3 arguments: MATLAB errors (METHOD is only set when
  nargin == 4); the port uses the documented default "nufft".
* get(f, "blockDiag") raises an error (MATLAB lists the case, but the
  property does not exist, so MATLAB errors too).
* disp/display: `show` prints MATLAB's text; `display` is Base.display.
* contourf of a SPHEREFUN: MATLAB uses the SEPARABLEAPPROX method (a flat
  plot in (lambda, theta)); `contourData(f::SphereFun)` always gives the
  sphere version (contour.m).
* `f(x)` with one argument raises MATLAB's error (only (lambda, theta) and
  (x, y, z) evaluation).
* test_power uses `mpower(cos(xyz), cos(xyz))` for MATLAB's `.^` in the
  reference function; test_rank/test_inherited/... use the m* elementary
  functions (mexp, mcosh, ...) where MATLAB's results are libm-exact.
* Tests with random data (feval, fevalm, plus, projection, rotate,
  randnfunsphere) use Julia's RNG: their checks do not depend on the values
  drawn.
