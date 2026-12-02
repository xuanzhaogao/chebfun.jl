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
| plotdata.jl | Plot data: surfData (sphere, "bumpy", map projections equirectangular/hammer/albers/eckert2/winkel3/mercator/sinusoidal, "grid"), plotData (pivot plot on the sphere with the circles through the pivots, "zebra"), contourData, contour3Data, plotcoeffs2Data, quiverData(fx, fy, fz) |
| spherefunv.jl | Constructor, empty objects, and vertical concatenation |
| spherefunv_methods.jl | Coefficient transforms, composition, arithmetic, vector calculus, Helmholtz decomposition, evaluation, indexing, display, and icosahedral quiver nodes |
| graphics.jl | `ChebAxes` methods for sphere and map surfaces, phase portraits, pivot plots, level curves, Fourier coefficient plots, vector fields, and `spherefun_plotEarth` (`plotEarth`) |
| parula.jl | RGB samples from MATLAB R2025a's documented `parula(256)` output and linear resampling for contour palettes |
| CoastData.bin, CoastData.LICENSE | The 8,553-by-3 `coast` array from upstream Chebfun's `CoastData.mat`, bundled with its BSD license. The bytes are column-major little-endian Float64 values. |

Inherited methods (abs, sqrt, log, exp, sin, cos, tan, tand, sinh, cosh,
tanh, real, imag, minus, mtimes, rdivide, ldivide, mrdivide, mldivide, power,
uminus, uplus, transpose, ctranspose, cdr, isempty, isequal, isreal, iszero,
length, size, vscale, simplify, singleSignTest, pivots, rank, qr, chol,
diag, trace, flipud/fliplr/flipdim, squeeze, max/min/max2/min2,
minandmax2est, mean2, std2, median, surfacearea, normalizePivots,
normalizeRowsAndCols, fevalm, ...) are the SEPARABLEAPPROX methods of
src/chebfun2, which call the SPHEREFUN overloads (compose, plus, times,
sample, sum2, ...) by dispatch, exactly as MATLAB's `foo@separableApprox`.

## MATLAB file inventory

The constructor files map to the lowercase Julia constructors and their internal
construction methods. The class wrappers use Julia dispatch to the shared
`SeparableApprox` methods. Both classes use `show` and `display` for the MATLAB
display methods. The test files below have matching names under `test/` with
the `.jl` extension.

### `@spherefun/` (132 files)

```text
BMCsvd.m abs.m biharm.m biharmonic.m cdr.m chebcoeffs2.m chol.m coeffs2.m
coeffs2spherefun.m coeffs2vals.m combine.m complex.m compose.m conj.m constructor.m
contour.m contour3.m contourf.m cos.m cosh.m ctranspose.m cumprod.m cumsum.m cumsum2.m
curl.m dblquad.m diag.m diff.m disp.m display.m domainCheck.m domainarea.m exp.m
extractPole.m fastSphereEval.m feval.m fevalm.m flipdim.m fliplr.m flipud.m
gaussfilt.m get.m grad.m gradient.m helmholtz.m horzcat.m imag.m integral.m
integral2.m iscolat.m isempty.m isequal.m isreal.m iszero.m lap.m laplacian.m
ldivide.m length.m log.m lu.m max.m max2.m mean.m mean2.m median.m mesh.m min.m min2.m
minandmax2.m minandmax2est.m minus.m mldivide.m mrdivide.m mtimes.m norm.m
normalizePivots.m normalizeRowsAndCols.m partition.m pivotplot.m pivots.m plot.m
plotEarth.m plotcoeffs.m plotcoeffs2.m plus.m poisson.m power.m prod.m
projectOntoBMCI.m qr.m quad2d.m quiver.m quiver3.m rank.m rdivide.m real.m restrict.m
roots.m rotate.m sample.m sampleTest.m simplify.m sin.m singleSignTest.m sinh.m size.m
spherefun.m sphf2cartf.m sphharm.m sqrt.m squeeze.m std.m std2.m subsref.m sum.m
sum2.m surf.m surface.m surfacearea.m svd.m tan.m tand.m tanh.m times.m trace.m
transpose.m uminus.m uplus.m vals2coeffs.m vertcat.m vscale.m waterfall.m
```

### `@spherefunv/` (48 files)

```text
coeffs2.m coeffs2spherefunv.m coeffs2vals.m compose.m conj.m cross.m ctranspose.m
curl.m diff.m disp.m display.m div.m divergence.m dot.m feval.m get.m
helmholtzdecomp.m horzcat.m imag.m isempty.m ldivide.m minandmax2est.m minus.m
mldivide.m mrdivide.m mtimes.m norm.m normal.m plus.m power.m quiver.m quiver3.m
rdivide.m real.m size.m spherefunv.m subsref.m tangent.m times.m transpose.m uminus.m
unormal.m uplus.m vals2coeffs.m vertcat.m vort.m vorticity.m vscale.m
```

### `tests/spherefun/` (41 files)

```text
test_BMCsvd.m test_HelmholtzSolver.m test_Poisson.m test_abs.m test_biharm.m
test_cdr.m test_coeffs2.m test_coeffs2vals_vals2coeffs.m test_composition_operators.m
test_constructor.m test_contour3.m test_curl.m test_diff.m test_emptyObjects.m
test_feval.m test_fevalm.m test_gaussfilt.m test_get.m test_grad.m test_inherited.m
test_isempty.m test_iszero.m test_laplacian.m test_minandmax2est.m test_norm.m
test_optimization.m test_partitionCombine.m test_plotting.m test_plus.m test_power.m
test_projection.m test_rank.m test_roots.m test_rotate.m test_sample.m test_sphharm.m
test_subsref.m test_sum2.m test_svd.m test_times.m test_vertcat.m
```

### `tests/spherefunv/` (23 files)

```text
test_arithmetic.m test_coeffs_vals.m test_compose.m test_conj_imag_real.m
test_constructor.m test_cross.m test_curl.m test_div.m test_dot.m test_empty.m
test_feval.m test_helmholtzdecomp.m test_minandmax2est.m test_plotting.m test_size.m
test_subsref.m test_syntax.m test_tangentnormal.m test_times_divide.m test_transpose.m
test_vectorRelations.m test_vertcat.m test_vort.m
```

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

### Vector cross product

The 18 vector comparisons in `tools/compare/cases_spherefunv.jl` gave 17
passes and one length difference at relative tolerance `1e-13`. The
cross-product value and norm comparison had relative error `5.14e-16`.

For the `sphv cross lens` case, let `p = F[3] .* G[1]` and
`q = F[1] .* G[3]`. The middle component is `p - q`. The ranks and
both slice lengths agree for the inputs and all six gradient components.
The following triples contain the rank, longitude slice length, and
colatitude slice length. The second Julia run calls
`use_fftw_library(joinpath(matlabroot, "bin", "glnxa64", "libmwfftw3.so"))`
before constructing the inputs.

| Object | MATLAB R2025a | Julia FFTW 3.3.11 | Julia with MATLAB FFTW 3.3.8 |
|---|---:|---:|---:|
| `p` | (15, 45, 71) | (15, 45, 71) | (15, 45, 75) |
| `q` | (18, 45, 71) | (18, 45, 73) | (18, 45, 71) |
| `p - q` | (18, 45, 71) | (18, 45, 73) | (18, 45, 75) |

MATLAB's vectorized operation was instrumented to record both factors and
their product at every query from the spherefun constructor. For `p`, Julia's
evaluated factors differed from MATLAB's by at most `1.26e-15` in absolute
value. Replaying the MATLAB product samples produced identical query grids
and reproduced both MATLAB ranks and lengths with each FFTW library. The
end-to-end length difference is sensitive to rounding in the evaluated
inputs as well as the FFT backend. Changing the FFT library alone moves
the end-to-end difference to a different product.

## Tests

| Julia suite | Pass | Fail | Error | Broken |
|---|---:|---:|---:|---:|
| `test/spherefun` | 670 | 0 | 0 | 0 |
| `test/spherefunv` | 114 | 0 | 0 | 0 |
| `test/chebfun2` | 587 | 0 | 0 | 4 |
| `test/chebfun2v` | 244 | 0 | 0 | 1 |
| `test/plotting` | 177 | 0 | 0 | 0 |
| `test/spherefun/test_render_gr.jl` (Plots/GR) | 9 | 0 | 0 | 0 |

Poisson, Helmholtz, Gaussian filtering and vector Helmholtz decomposition
use the merged linop matrices `trigspec_diffmat` and `trigspec_multmat`.
The plotting tests exercise the public plotting entry points, hold state and
limits through `ChebAxes`. With Plots on the load path, the headless GR test
checks independent sphere colors, the Hammer map's orientation, aspect ratio
and grid alignment, mapped and pivot contour fills, and RGB surface colors.
It also runs on its own with
`OPENBLAS_NUM_THREADS=1 julia --project=. test/spherefun/test_render_gr.jl`.
MATLAB R2025a also passed the original seven plotting checks across both
classes, and returned the 8,553 coast points with the requested line style.

## Shared plotting and composition

* The original scalar spherefun composition check is enabled in
  `test/chebfun2/test_subsref.jl` at its MATLAB tolerance.
* The remaining broken shared-suite checks cover diskfun and diskfunv
  compositions (three checks) and the MATLAB built-in `quad2d` for plain
  function handles (two checks).
* GR uses explicit face colors from `CData` on parametric meshes. For
  interpolated shading each face uses its mean corner value. Top-down
  nonrectangular maps use planar polygons in the same coordinate system as
  their grid. The graphics model keeps the full coordinates and color data.
* Pivot plots and scalar `quiver(fx, fy, fz)` keep existing axes children
  and restore hold. Zebra plots use the effective axes color limits.
* Mapped `contourf(x, y, f)` checks all three domains and samples the three
  functions on the same parameter grid. The recipe clips mapped cell
  triangles to the contour bands and draws the lines in mapped coordinates.
  Filled contours also render underneath the sphere in pivot plots.
* For the default 200-point grid of `f(x,y,z) = z`, both sphere contour
  methods draw the ten MATLAB curves, including the north pole.
  `LevelStep = 0.4` draws five curves and a count of `2.7` draws two.
  The ordinary contour keeps automatic limits with nominal unit-sphere
  bounds. From `[-1, 1]`, adding a held point at `x = 10` extends the
  x-limits to `[-1, 10]`. An unheld `contour3` uses `[-1.15, 1.15]`.
* The MATLAB R2025a quiver scales for the three copies of `f=z` are
  `0.07902607796936` for scalar inputs and `0.03556173508621` for a vector
  input. The renderer draws open arrowheads using `MaxHeadSize` and honors
  `ShowArrowHead`.
* Truecolor surfaces use the three RGB channels directly for the faces.
  RGB arrays are excluded from automatic color limits.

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
  contour lines use the clean-room contourc of chebfun2. The automatic
  level rule uses decimal 1–2–5 steps inferred from MATLAB R2025a
  `LevelList` and `LevelStep` outputs. Endpoint rounding can differ when the
  field spans only one floating-point increment. Both sphere contours
  assign colors from `parula` using the complete level list, including
  levels with no curves. Explicit colors use the given style.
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
