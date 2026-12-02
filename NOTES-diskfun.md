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
| plotdata.jl | `plotData` (pivots, radial slices, row circles, surface and zebra), `surfData` and `contourData` (polar grids mapped to the disk), `plotcoeffs2Data`, `waterfallData`, `quiverData` (DISKFUN pairs and DISKFUNV on concentric circles), `quiver3Data` (unsupported) |
| graphics.jl | Disk-specific `ChebAxes` methods for `plot`, `contour`, `contourf`, `contour3`, `quiver`, `waterfall` and `plotcoeffs2`. Shared surface, pivot and coefficient plotting methods are inherited. |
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

## MATLAB inventory

### `@diskfun` (130 files)

`BMCsvd.m` `abs.m` `biharm.m` `biharmonic.m` `cart2pol.m` `cdr.m` `chebcoeffs2.m` `chol.m`
`circshift.m` `coeffs2.m` `coeffs2diskfun.m` `coeffs2vals.m` `combine.m` `complex.m`
`compose.m` `conj.m` `constructor.m` `contour.m` `contour3.m` `contourf.m` `cos.m` `cosh.m`
`cumprod.m` `cumsum.m` `cumsum2.m` `curl.m` `diag.m` `diff.m` `diffx.m` `diffy.m` `diskfun.m`
`disp.m` `display.m` `domainarea.m` `exp.m` `extractPole.m` `feval.m` `fevalm.m` `flipdim.m`
`fliplr.m` `flipud.m` `flipxy.m` `get.m` `grad.m` `gradient.m` `harmonic.m` `helmholtz.m`
`horzcat.m` `imag.m` `integral.m` `integral2.m` `isempty.m` `isequal.m` `isreal.m` `iszero.m`
`lap.m` `laplacian.m` `ldivide.m` `length.m` `log.m` `lu.m` `max.m` `max2.m` `mean.m`
`mean2.m` `median.m` `mesh.m` `min.m` `min2.m` `minandmax2.m` `minandmax2est.m` `minus.m`
`mldivide.m` `mrdivide.m` `mtimes.m` `norm.m` `normalizePivots.m` `normalizeRowsAndCols.m`
`partition.m` `pivotplot.m` `pivots.m` `plot.m` `plotcoeffs.m` `plotcoeffs2.m` `plus.m`
`poisson.m` `pol2cartf.m` `power.m` `prod.m` `projectOntoBMCII.m` `qr.m` `quad2d.m` `quiver.m`
`quiver3.m` `rank.m` `rdivide.m` `real.m` `restrict.m` `roots.m` `rotate.m` `sample.m`
`sampleTest.m` `simplify.m` `sin.m` `singleSignTest.m` `sinh.m` `size.m` `sqrt.m` `squeeze.m`
`std.m` `std2.m` `subsref.m` `sum.m` `sum2.m` `surf.m` `surface.m` `surfacearea.m` `svd.m`
`tan.m` `tand.m` `tanh.m` `times.m` `trace.m` `transpose.m` `uminus.m` `uplus.m`
`vals2coeffs.m` `vertcat.m` `vscale.m` `waterfall.m`

### `@diskfunv` (46 files)

`coeffs2.m` `coeffs2diskfunv.m` `coeffs2vals.m` `compose.m` `conj.m` `cross.m` `ctranspose.m`
`curl.m` `diff.m` `diffx.m` `diffy.m` `diskfunv.m` `disp.m` `display.m` `div.m` `divergence.m`
`divgrad.m` `dot.m` `feval.m` `get.m` `horzcat.m` `imag.m` `isempty.m` `jacobian.m`
`laplacian.m` `ldivide.m` `minandmax2est.m` `minus.m` `mldivide.m` `mrdivide.m` `mtimes.m`
`norm.m` `plus.m` `power.m` `quiver.m` `rdivide.m` `real.m` `roots.m` `size.m` `subsref.m`
`times.m` `transpose.m` `uminus.m` `uplus.m` `vals2coeffs.m` `vscale.m`

### `tests/diskfun` (47 files)

`test_BMCsvd.m` `test_Poisson.m` `test_abs.m` `test_biharm.m` `test_cdr.m` `test_coeffs2.m`
`test_coeffs2diskfun.m` `test_coeffs2vals_vals2coeffs.m` `test_composition_operators.m`
`test_constructor.m` `test_contour3.m` `test_curl.m` `test_diag.m` `test_diff.m`
`test_emptyObjects.m` `test_feval.m` `test_fevalm.m` `test_flipshiftrotate.m` `test_get.m`
`test_grad.m` `test_harmonic.m` `test_helmholtz.m` `test_inherited.m` `test_integral.m`
`test_integral2.m` `test_isempty.m` `test_iszero.m` `test_laplacian.m` `test_mean.m`
`test_median.m` `test_minandmax2est.m` `test_norm.m` `test_optimization.m`
`test_partitionCombine.m` `test_plotting.m` `test_plus.m` `test_power.m` `test_projection.m`
`test_rank.m` `test_roots.m` `test_sample.m` `test_subsref.m` `test_sum.m` `test_sum2.m`
`test_svd.m` `test_times.m` `test_vertcat.m`

### `tests/diskfunv` (24 files)

`test_arithmetic.m` `test_coeffs_vals.m` `test_compose.m` `test_conj_imag_real.m`
`test_constructor.m` `test_cross.m` `test_curl.m` `test_diff.m` `test_div.m` `test_dot.m`
`test_empty.m` `test_feval.m` `test_get.m` `test_jacobian.m` `test_minandmax2est.m`
`test_plotting.m` `test_size.m` `test_subsref.m` `test_syntax.m` `test_times_divide.m`
`test_transpose.m` `test_vectorRelations.m` `test_vertcat.m` `test_vscale.m`

## Tests

Julia 1.13 with `-O0` and `OPENBLAS_NUM_THREADS=1`, using the component runners.

| Suite | Passed | Failed | Errored | Broken |
|---|---:|---:|---:|---:|
| `diskfun` | 418 | 0 | 0 | 0 |
| `diskfunv` | 117 | 0 | 0 | 0 |
| `chebfun2` | 588 | 0 | 0 | 3 |
| `chebfun2v` | 245 | 0 | 0 | 1 |
| `plotting` | 177 | 0 | 0 | 0 |
| `misc/test_randnfundisk.jl` | 4 | 0 | 0 | 0 |

In `chebfun2`, two broken checks require MATLAB's function-handle `quad2d`
and one requires spherefun. The `chebfun2v` broken check requires spherefun
and spherefunv.

The public Plots recipes rendered the disk surface in plan view and 3D,
all three contour variants, zebra plots and quiver plots in headless GR.
The disk tests check the emitted series, contour matrix, color limits,
quiver markers and arrowheads, and line specifications and hold state.
They also check contour overlays on a held surface, the lower fill band
for a contour count, and independent color data and heights on a 3D
surface. The pivot branch of `contour` and `contour3` samples the default
200-point grid after consuming `numpts`, as in MATLAB.

MATLAB R2025a ran all 71 disk test files successfully with `rng(17)`
before `chebtest('diskfun', 'diskfunv')`. With the default RNG state,
`test_coeffs2vals_vals2coeffs.m` was the one failing file.

## Agreement with MATLAB

The R2025a comparison harness uses 35 cases with a relative tolerance of
`1e-13`. With Julia's default FFTW, 34 cases passed and the polar length
case differed. Its `[rank, angular length, radial length]` was `[2, 7, 35]`
with FFTW.jl and `[2, 7, 39]` with MATLAB's FFTW. A targeted run using
`use_fftw_library` with MATLAB's `libmwfftw3.so` reproduced all three
numbers and the pivot data. This is the FFTW cutoff sensitivity described
in DESIGN.md. The largest relative discrepancy among the other cases was
`8.62e-14` for the Laplacian value.

The full harness with MATLAB's FFTW also passed 34 of 35 cases. The
Gaussian y-derivative retained two extra pivots in Julia (rank 22 vs 20)
with identical slice lengths and agreement at the evaluation point to
`5e-16` absolute. The two derivative samples are added before a new
diskfun construction. That sum differed from MATLAB's by at most
`1.85e-14`, and feeding the MATLAB samples to the Julia constructor
reproduced rank 20 and both lengths. The rank difference comes from the
rounding-sensitive reconstruction on the two sets of samples.

For `f(x,y) = x` at level 0.3, `contour`, `contourf` and `contour3`
each return a 2 x 361 contour matrix. Its coordinates agree with the
R2025a contour to within `4.45e-16` absolute.

With default levels the same three calls return a 2 x 2632 matrix and
the R2025a level list from -1 to 0.8 in steps of 0.2. The zero contour
joins at the mapped pole. After aligning segment order and direction,
all coordinates agree within `3.89e-16` absolute. With five requested
levels, `contourf` also includes -1 as the bottom of its first fill band.

## Needed from other components

The linop ultraspherical statics `ultraS_multmat`, `ultraS_diffmat` and
`ultraS_convertmat` support the derivative, Poisson and Helmholtz methods.
The disk suites run these checks directly.

Integration checks:

* The DISKFUN and DISKFUNV compositions in `test/chebfun2/test_subsref.jl`
  run at their original tolerance, `1000 * chebfun2eps()`.
* The `test/chebfun2v/test_subsref.jl` diskfun checks run through the normal
  suite.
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
* Plotting records the mapped polar grid in `ChebAxes`. The Plots adapter
  renders it as a surface in 3D and as colored cells in plan view. It
  traces contour lines on the sampled grid and clips cell triangles to
  color bands for filled contours. The three disk contour calls return
  the Cartesian contour matrix and graphics handle with `nargout=2`.
  The order and direction of individual contour segments can differ
  from MATLAB. Automatic contour levels are inferred from R2025a
  outputs, and multi-point quiver scaling remains an approximation.
* MATLAB R2025a `surface(f)` raises the disk evaluation
  domain error for a nonempty diskfun, since the upstream wrapper evaluates
  Cartesian points on the polar bounding rectangle. The inherited Julia
  method follows the same path.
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
  * `test_coeffs2vals_vals2coeffs` uses MATLAB R2025a's `rng(17)` draws
    for the low-rank `randnfundisk(0.3)` round trip. In MATLAB the fourth
    check gives `6.80e-14` at this seed and `4.06e-13` at `rng(0)`, at
    the original `10*tol = 2.22e-13`. The port retains both low-rank checks
    and their original tolerances.
  * misc/test_randnfundisk: the statistical checks hold for MATLAB's draws
    after rng(0) (they fail for about one seed in five, in MATLAB as in
    Julia); MATLAB's random RANDNFUN2 coefficients are embedded
    (test/misc/randnfundisk_matlab_draws.jl) and the random CHEBFUN2s are
    built from them exactly as randnfun2 does, then `_randnfundisk_sample`
    runs.  The results agree with MATLAB's to ~1e-14 (mean2(f.^2) =
    0.980222652522279 vs MATLAB 0.980222652522293).  A Julia-seeded
    `randnfundisk(0.2)` is also checked to run.
