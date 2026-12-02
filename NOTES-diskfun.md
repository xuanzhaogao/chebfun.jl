# NOTES: diskfun component

Port of @diskfun (all 130 files), @diskfunv (all 46 files) and the top-level
`randnfundisk.m` to `src/diskfun/`, with the tests of tests/diskfun (47
files), tests/diskfunv (24 files) and tests/misc/test_randnfundisk.m.

## Files

| file | contents |
|------|----------|
| types.jl | `DiskFun <: SeparableApprox` (cols, rows, pivotValues, pivotLocations, domain, idxPlus, idxMinus, nonZeroPoles; `setproperty!` normalises assigned values as MATLAB stores them) and `DiskFunv` (components, isTransposed, domain, nComponents) |
| constructor.jl | @diskfun/diskfun.m + constructor.m: `diskfun(...)` with all options (Cartesian / "polar" functions, numeric values, fixed rank K, fixed lengths [M N], "coeffs", "vectorize", "eps", pref, strings), Phase I (GE with 2x2 pivots on the even/odd parts, pole removal), Phase II (resolution of the column/row slices), constructFromDouble, getPoints, getTol, adjustPivotLocations, checkPole, fixTheRank, vectorCheck, str2op |
| diskfun.jl | feval (Cartesian, polar, contour, radial/angular slices, tensors), call syntax `f(x,y)`, `f(t,r,"polar")`, `f(x,y,"cart")`, `f(:,r)`, `f(t,:)`, subsref, sample, get, domainarea, projectOntoBMCII, extractPole, partition, combine, sampleTest, `diskfun_pol2cartf`, cart2pol, coeffs2, chebcoeffs2, `diskfun_coeffs2vals`, `diskfun_vals2coeffs`, `diskfun_coeffs2diskfun`, show (disp/display) |
| arith.jl | plus (extractPole + partition + compression plus of the even and odd parts + addPoles), times (rank-1 fast path with parity bookkeeping), compose (one- and two-argument ops, CHEBFUN with 1 or 2 columns, CHEBFUN2, CHEBFUN2V), complex (error) |
| calculus.jl | sum (dim 1 with the measure r dr, dim 2), sum2, integral2/quad2d (whole disk, polar sectors), integral (unit circle, contours), mean, median, cumsum/cumsum2/cumprod (errors), diag, trace, diff (coefficient-space x/y derivatives, iterated), diffx, diffy, gradient, grad, laplacian, lap, biharm, biharmonic, curl |
| linalg.jl | svd (weighted diskQR), svdvals, BMCsvd, norm (2/"fro", Inf/"max", even p), lu (error), chol, minandmax2, max2, min2, roots (zero contours; common zeros of two diskfuns), restrict (error), circshift, rotate, flipxy, fliplr, flipud, flipdim, vertcat (-> DISKFUNV) |
| poisson.jl | static methods `diskfun_poisson`, `diskfun_helmholtz` (ultraspherical/Fourier, Sherman-Morrison per wave number), `diskfun_harmonic` (Dirichlet and Neumann) |
| diskfunv.jl | @diskfunv: constructor `diskfunv(...)`, statics `diskfunv_coeffs2diskfunv`, `diskfunv_coeffs2vals`, `diskfunv_vals2coeffs`, coeffs2, compose, conj/real/imag, uminus/uplus, cross, curl, diff/diffx/diffy, divergence/div, divgrad, dot, jacobian, laplacian, feval/call/subsref/get, horzcat (error), isempty, isequal, minandmax2est, norm, roots, size, transpose/ctranspose, vscale, plus/minus/times/mtimes/rdivide/ldivide/mldivide/mrdivide/power and the Julia operators, show |
| plotdata.jl | plot DATA (no graphics, as for chebfun2): plotData (pivot plot in Cartesian coordinates with column slices and row circles / surface / zebra), surfData (polar grid mapped to the disk), contourData (contour, contourf, contour3), plotcoeffs2Data, waterfallData, quiverData (DISKFUN pairs and DISKFUNV, arrow locations on concentric circles), quiver3Data (error) |
| randnfundisk.jl | top-level `randnfundisk` (split into the RANDNFUN2 call and `_randnfundisk_sample`, the polar sampling part, so the test can feed MATLAB's random draws) |

MATLAB static methods are named `diskfun_<meth>` / `diskfunv_<meth>`.  The
@diskfun wrappers of @separableApprox methods (length, size, cdr, fevalm,
isempty, isequal, isreal, iszero, vscale, simplify, pivots, rank, qr,
squeeze, transpose, uminus, uplus, minus, mtimes, rdivide, ldivide,
mldivide, mrdivide, power, abs, sqrt, exp, log, sin, cos, tan, tand, sinh,
cosh, tanh, real, imag, conj, max, min, mean2, std, std2, prod,
surfacearea, minandmax2est, normalizePivots, normalizeRowsAndCols,
singleSignTest, horzcat, mesh, pivotplot, plotcoeffs, surface) are the
generic `SeparableApprox` methods of src/chebfun2, which dispatch to the
DISKFUN sample, compose, plus, times, sum, ... above.

## Tests

(Fresh julia, `OPENBLAS_NUM_THREADS=1 julia --project=. test/<dir>/runtests.jl`.)

RESULTS_PLACEHOLDER

## Agreement with MATLAB

AGREEMENT_PLACEHOLDER

## Needed from other components

Nothing is missing any more: the ultraS statics of linop (`ultraS_multmat`,
`ultraS_diffmat`, `ultraS_convertmat`, used by diff and the Poisson /
Helmholtz solvers) are on main.  The tests that use them are guarded with
`isdefined(Chebfun, :ultraS_multmat)` (they were `@test_broken` before linop
was merged; they now run and pass).

For the integrator (other components' tests that can now be switched on):

* test/chebfun2/test_subsref.jl, pass(26) and pass(27) (currently
  `@test_broken false  # needs diskfun`) pass with:

  ```julia
  f = diskfun((x, y) -> x + y)
  g = chebfun2((x, y) -> x^2 + y, [-2, 2, -2, 2])
  @test norm(g(f) - diskfun((x, y) -> (x + y)^2)) < tol
  F = diskfunv((x, y) -> x, (x, y) -> y)
  g = chebfun2((x, y) -> x + y)
  @test norm(g(F) - diskfun((x, y) -> x + y)) < tol
  ```
* test/chebfun2v/test_subsref.jl: its diskfun block (guarded by
  `isdefined(Chebfun, :diskfun)`) now runs and passes (chebfun2v suite:
  235 passed, 6 broken).
* test/chebfun/test_subsref.jl: the diskfun checks of its last block (g(f)
  with a chebfun g and a diskfun f, 1 and 2 columns) pass; that block also
  needs chebfun3 and spherefun.
* +cheb/gallerydisk.m, +cheb/xydisk.m (cheb component) and
  @ballfun/diskfun.m (ballfun) build DISKFUNs with `diskfun(...)`.

## Deviations from MATLAB and why

* Function handles are evaluated pointwise (DESIGN 4): the "vectorize" flag
  is a no-op for Julia functions and vectorCheck only checks `VecOp`s.
  Internal handles that MATLAB evaluates on whole matrices (compose, ...) are
  `VecOp`s, so that the meshgrid fast path of feval is used as in MATLAB.
* compose with a CHEBFUN2 / CHEBFUN2V: MATLAB evaluates `real(f)` and
  `imag(f)` inside the function handle, i.e. constructs both DISKFUNs at
  every evaluation; the port constructs them once (same values).
* minandmax2 (rank > 1): MATLAB first tries FMINCON (Optimization Toolbox);
  the port uses MATLAB's fallback, FMINSEARCH on the unconstrained problem,
  with the Nelder-Mead implementation `_sa_fminsearch` of chebfun2 (as
  chebfun2 does).  test_optimization passes at its tolerance.
* `svd(f::DiskFun)` returns `(U, S, V)` by default and `svdvals(f)` the
  singular values (Julia convention, as for CHEBFUN2); MATLAB `s = svd(f)`
  is `svdvals(f)` in the tests.  `BMCsvd(f)` keeps MATLAB's default (values;
  `nargout = 3` for U, S, V).
* diff: the 1/r multiplication solves with MATLAB's sparse tridiagonal
  matrix `Mn`; MATLAB's sparse backslash uses its tridiagonal solver, the
  port a `Tridiagonal` LU (partial pivoting).  The Helmholtz systems use
  Julia's sparse `\` (UMFPACK; MATLAB uses its banded solver).  Results agree
  to rounding.
* BMCsvd of the zero function with three outputs refers to undefined
  variables in MATLAB (an error); the port throws a ChebfunError.
* @diskfunv/times.m multiplies the first component by G(2) for the second
  component, and @diskfunv/ldivide.m sets `Fc = F.nComponents` (then
  indexes it): evident typos, the intent is ported.
* constructFromDouble calls `getPoints(n, m)` with the numbers of rows and
  columns swapped; ported as is (it only affects the stored pivot
  locations).
* `diskfun(str)` with one variable: MATLAB builds a handle of one variable
  (which the constructor then rejects); the port returns a one-argument
  function, rejected with the same error.
* Empty objects: `sum(diskfun())` etc. return `Float64[]`, `coeffs2` returns
  `nothing`, `size(diskfunv())` returns `()` (MATLAB `[]`).
* Plotting: only the data parts are ported (plotdata.jl, see the table);
  the graphical methods (plot, surf, surface, contour, contourf, contour3,
  quiver, waterfall, plotcoeffs, plotcoeffs2, pivotplot) belong to the
  plotting component, which can use these data functions.  The diskfun
  plotting tests check the data functions (and the [-1 1 -1 1] axis
  limits).
* Tests:
  * MATLAB tests that store `norm(...)` in `pass(j)` (test_diag pass(2-11),
    test_coeffs2diskfun pass(4), diskfunv/test_coeffs_vals pass(8-9)) pass
    in MATLAB for any nonzero value; the intent (`norm(...) < tol`) is
    checked.
  * test_feval pass(12) calls `g(1,1)` of a 3-argument handle whose first
    operation is `feval(D,1,1)`; the port calls `feval(D, 1, 1)`.
  * test_Poisson / test_helmholtz pass boundary data `@(t,r) ...` called
    with one argument; the port passes functions of theta.
  * Test functions use `mpower(x, n)` for MATLAB's `x.^n` (n != 2), so that
    the samples, and hence the lengths and ranks, equal MATLAB's (Julia's
    `x^4` is not correctly rounded; with it e.g. sin(x^4)cos(5y) gets column
    length 39 instead of MATLAB's 37 and the third derivative in
    diskfunv/test_diff an extra noise-level term).
  * diskfunv/test_feval: MATLAB's draws after rng(9) are embedded for the
    point (th, rad) (other draws may put rad off the disk).
  * misc/test_randnfundisk: the statistical checks hold for MATLAB's draws
    after rng(0) (they fail for about one seed in five, in MATLAB as in
    Julia); MATLAB's random RANDNFUN2 coefficients are embedded
    (test/misc/randnfundisk_matlab_draws.jl) and the random CHEBFUN2s are
    built from them exactly as randnfun2 does, then `_randnfundisk_sample`
    runs.  The results agree with MATLAB's to ~1e-14 (mean2(f.^2) =
    0.980222652522279 vs MATLAB 0.980222652522293).  A Julia-seeded
    `randnfundisk(0.2)` is also checked to run.
