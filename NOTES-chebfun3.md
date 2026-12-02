# chebfun3 component: port notes

Component directory `src/chebfun3/` (types in `src/chebfun3/types.jl`), tests in
`test/chebfun3/`, `test/chebfun3v/`, `test/chebfun3t/`, MATLAB comparison cases in
`tools/compare/cases_chebfun3.jl`.

## What is ported

All MATLAB files of `@chebfun3` (116), `@chebfun3v` (49), `@chebfun3t` (37), the
top-level `chebfun3eps.m` and `outerProd.m` (chebpts3 already existed in
src/toplevel).

| file | contents |
|---|---|
| `types.jl` | `ChebFun3` (cols, rows, tubes :: ChebFun; core :: 3D array; domain), `ChebFun3v` (components, nComponents, isTransposed), `ChebFun3t` (coeffs, vscale, domain); field assignment normalises the core / coeffs to a 3D Float64/ComplexF64 array |
| `static.jl` | static methods `txm`, `unfold`, `fold`, `vals2coeffs`, `coeffs2vals` (as `meth(ChebFun3, ...)`), `chebfun3_outerProd`, `chebfun3_myind2sub`, `chebfun3_discreteHOSVD`; MATLAB array helpers (ndims/size/permute/squeeze with MATLAB trailing-singleton semantics, ndgrid/meshgrid) |
| `mt19937.jl` | MT19937 generator (from the published algorithm) reproducing MATLAB's `rng(seed,'twister')` + `randi`, needed by chebfun3f's random initial indices |
| `constructor.jl` | `chebfun3` (constructor.m, parseInputs, vectorCheck, str2op, fixTheRank), `chebfun3f.m` (default), `chebfun3classic.m` (slice-Tucker, incl. dimCluster, phases 1-3), `chebfun3double.m`, private `sampleTest.m` / `singleSignTest.m`, `chebfun3eps` |
| `feval.jl` | feval (scalar/vector/matrix/tensor cases, slices `f(x,:,:)` etc., curves), fevalt, chebpolyval3, sample, subsref, get, tucker, rank, length, size, vscale, isempty, iszero, isreal, isequal, isPeriodicTech, domainCheck, domainvolume, ndf, permute, squeeze, vertcat, display |
| `arith.jl` | plus, minus, uminus, uplus, times, mtimes, rdivide, mrdivide, ldivide, mldivide, power, compose (also the CHEBFUN3/CHEBFUN3V branches of @chebfun/compose: `compose(F::ChebFun, op::ChebFun3)`), abs, sqrt, log, exp, sin, cos, tan, tand, tanh, sinh, cosh, real, imag, conj, complex; Julia operators and eager broadcasting |
| `calculus.jl` | sum, sum2, sum3, integral, integral2, integral3, cumsum, cumsum2, cumsum3, diff, diffx/y/z, mean, mean2, mean3, std, std2, std3, gradient/grad, normal, jacobian, laplacian/lap, biharmonic/biharm |
| `misc.jl` | hosvd, simplify, restrict, chebcoeffs3, coeffs3, max/min (along a dimension), max2/min2, max3/min3, minandmax3, minandmax3est, norm, root, top-level outerProd |
| `chebfun3v.jl` | the whole @chebfun3v class |
| `chebfun3t.jl` | the whole @chebfun3t class |
| `plotdata.jl` | data parts of plot, slice, isosurface, scan, surf, coreplot, plotcoeffs (`plotData`, `sliceData`, `isosurfaceData`, `scanData`, `surfData`, `coreplotData`, `plotcoeffsData`) |

## API conventions

* MATLAB handles `@(x,y,z) ...` are Julia functions evaluated pointwise; a
  `VecOp((x, y, z) -> ...)` is called on whole arrays (use it for handles built
  from chebfun3 objects, e.g. `VecOp((x,y,z) -> g(x,y,z))`: much faster and exactly
  MATLAB's vectorised evaluation).  Internal handles (arithmetic, compose, ...)
  are VecOps.  As in compat `evalop`, a DomainError of a pointwise function is
  turned into MATLAB's NaN / complex value.
* nargout-dependent outputs use `nargout` keywords: `rank(f; nargout=3)`,
  `length(f; nargout=3)`, `tucker(f; nargout=4)`, `hosvd(f; nargout=2|5)`,
  `chebcoeffs3/coeffs3(f; nargout=4)`, `chebpolyval3`/`sample(...; nargout=4)`,
  `minandmax3/max3/min3(f; nargout=2)`, `norm(f, Inf; nargout=2)`,
  `gradient/grad(f; nargout=3)`, `root(F::ChebFun3v; nargout=3)`.
* Static methods: `chebfun3.txm(T, A, k)` -> `txm(ChebFun3, T, A, k)` (same for
  unfold, fold, vals2coeffs, coeffs2vals and the ChebFun3t versions).
* `f{a,b,c,d,e,g}` -> `subsref(f, "{}", a, b, c, d, e, g)` (= `restrict`).
* `max(f)` / `min(f)` keep MATLAB's meaning (along x, a chebfun2); the global
  extrema are `max3`/`min3` (also `maximum(f)` / `minimum(f)`).
* `size(F::ChebFun3v)` is the tuple `(K, Inf, Inf, Inf)`.

## Test results (Julia 1.13.0, `-O1`, `OPENBLAS_NUM_THREADS=1`)

All 82 + 29 + 7 = 118 MATLAB test files are ported (one Julia file each).
Chebfun3t also includes the standalone FFTW regression.

| Suite | Files | Default pass / broken | Standalone FFTW pass / broken | MATLAB FFTW pass / broken | Bundled FFTW by path pass / broken |
|---|---:|---:|---:|---:|---:|
| test/chebfun3 | 82 | 838 / 1 | 838 / 1 | 838 / 1 | 838 / 1 |
| test/chebfun3v | 29 | 158 / 1 | 158 / 1 | 158 / 1 | 158 / 1 |
| test/chebfun3t | 8 | 98 / 0 | 98 / 0 | 98 / 0 | 98 / 0 |
| test/chebfun/test_compose_chebfuns.jl | 1 | 37 / 1 | 37 / 1 | 37 / 1 | 33 / 1 |
| test/chebtech | 55 | 832 / 0 | 832 / 0 | 832 / 0 | 832 / 0 |
| test/chebtech2 | 6 | 68 / 0 | 68 / 0 | 68 / 0 | 68 / 0 |

All suite runs above had zero failures and errors. Compose includes four
checks on the 17×5 mixed fixture once per distinct backend it selects. The
standalone FFTW regression skips when `/lib64/libfftw3.so.3` is absent.

With chebfun2 merged, all checks that needed chebfun2 (sum along one
dimension, slices `f(x,:,:)`, squeeze/restrict to 2D, max/min/mean/std along a
dimension, mtimes with chebfun/chebfun2, integral2, compose with
chebfun2/chebfun2v, composition with chebfun2 / chebfun2v arguments) pass. The
broken checks in chebfun3/test_subsref and chebfun3v/test_subsref need
**spherefun** (spherefunv, spherefun).
The chebfun3 code tests chebfun2/spherefun types by name (`_c3isa(x, :SphereFunv)`),
so nothing needs changing when spherefun is merged.

Tests that use `cheb.xyz` / `cheb.gallery3` (cheb component) inline the
corresponding chebfun3 constructions.

## Initial comparison with MATLAB (tools/compare/cases_chebfun3.jl, 53 cases)

39 cases agree to 1e-13.  The others:

* sum3 of functions whose integral is 0 (x*y*z + y^2*z, tanh(3(x+y+z)),
  sin(80x+y+z)): relative error of noise-level numbers; the absolute errors are
  ~1e-17.
* Tucker ranks and lengths: 11 of 13 functions (both constructors) agree
  exactly.  Differences: sin(80x+y+z) rows/tubes 14 vs 15; cos(100x)-cos(100y)
  -cos(100z) lengths 90/91 vs 89; 1/(1+x^2y^2z^2) on [-2,2]^3 (classic) 295 vs
  297; exp(f) 25 vs 26; tanh(3(x+y+z)) classic rank 52 vs 51.  These are
  noise-level chop / pivot decisions: the Chebyshev tails differ in the last
  bits because Julia's `sin`, `cos`, `tanh` differ from MATLAB's (DESIGN 5.28)
  and FFTW/BLAS differ.  With MATLAB-exact `mtanh` the classic tanh case gives
  exactly MATLAB's ranks and lengths [51 54 53 74 74 74]; with identical sample
  values and MATLAB's FFTW library, the chebfun3t coefficient sums agree bit for
  bit.

## R2025a parity re-check

### Tensor transforms

With an external FFTW library, the FFT compatibility layer batches the first
288 of 289 columns and transforms the last separately. The `ChebTech2`
conversions call matrix `mfft` and `mifft` with external FFTW. This applies to
both `chebfun3.vals2coeffs` and `chebfun3t.vals2coeffs` and their inverses.
Backend detection compares library handles and leaves FFTW.jl's cached
handle open. The selection works with MATLAB's `libmwfftw3` and standalone
builds.
With bundled FFTW, ChebTech2 uses single-column plans and tests conjugate
symmetry per column to keep real columns exactly real in mixed data. The
17×5 extraction and composition regression exercises the configured backend
and the bundled FFTW selected explicitly by path. The plan lock covers
backend selection, the batch, and any remaining columns. Backend switches
take the same lock. Probes queued switches before execution and between a
four-column batch and its last column. Both ChebTech2 conversions and
matrix `mfft` and `mifft` produced the same results as uninterrupted
transforms.

The cluster's `/lib64/libfftw3.so.3` reports `fftw-3.3.8-sse2-avx`
(`fftw-libs-double-3.3.8-12.el9.0.1.x86_64`). With this library selected
through `CHEBFUN_FFTW_LIBRARY`, both directions of the real and complex
FFTs match native single-thread R2025a in all 1,687 vector and 35,427
matrix output words. The probes cover lengths 16, 17, 19, 22, 32, 33, 38,
and 64 and matrix widths 3, 4, 5, and 9, including batched columns and
remainders. Comparisons include the sign bits of zeros. Before this fix,
the 32×9 real forward transform differed in 178 of 288 outputs (266 of
576 words). The 17³ and 33³ tensor conversions also match every word in
both directions for Chebfun3 and Chebfun3t. The standalone regression
checks the first eight batched columns and the separate ninth column for
a 32×9 real forward and conjugate-symmetric inverse transform.

When selected by path, Julia's bundled FFTW also uses the same
complex-to-complex fallback for power-of-two inverse lengths as the
default route. On the 33-point ChebTech2 `sin(x)` fixture, using
complex-to-real with the bundled library changed 14 coefficient words
and moved the cutoff from 14 to 16. The complex-to-complex fallback
restores the default coefficients bit for bit and matches MATLAB's cutoff
of 14 with either Julia's or MATLAB's input samples.

The external batch plans use temporary aligned FFTW buffers. Each call
destroys its plan and frees both buffers, including when planning fails.
Batching 65³, 97³, and 129³ tensors previously retained 151.25 MiB of native
buffers after garbage collection and switching to default FFTW. The same
probe now shows zero cached batch buffers at every size. Instrumented runs
also verified plan destruction and buffer release for each transform kind,
and buffer release if the second allocation or plan creation fails.
With MATLAB's library, both transforms also match bit for bit on real and
mixed 5-column matrices at lengths 17, 19, and 33.

For the 17×17×17 tensor sampled from `exp(x*y*z)`, the Chebyshev points and
samples (`mexp` in Julia) agree with R2025a. Using MATLAB's FFTW via
`use_fftw_library`, the old inverse FFT path differed in 3101, 752, and 357
of 4913 coefficients on modes 1–3 when each mode received the matching
MATLAB unfolding. The matrix inverse FFT agrees on every coefficient in
each mode. The full forward and inverse tensor conversions match all
4913 entries at 17³ and all 35937 entries at 33³. Default FFTW differs by
up to 1.11e-16 in the forward tensor and 8.88e-16 in the inverse.

### Chebfun3t happiness reduction

For unfoldings with at least two rows, single-thread R2025a adds columns
in order. It uses 1024-column partial sums at a width of 2048 or more, or
when the unfolding has at least 16 rows and more than 20,000 entries.
The partial sums are themselves added in order. All 22 shape probes match
bit for bit, including 16×1250, 16×1251, 15×2047, and 15×2048. A single
row uses MATLAB's vector reduction.

For the identical 33×33×33 coefficient tensor of `exp(x*y*z)`, Julia's
previous reduction differed in 69 of 99 row sums. The new reduction
matches all of them bit for bit. It also matches all 51 sums from the
17×17×17 tensor. The cutoff regression folds the same 33×1089 matrix
into each mode at tolerance `2^-51`. MATLAB's leading row sum is
`0x3ff0000000000020` in each mode, and the happiness check accepts cutoff
1. The old reduction gave leading row sum 1 and requested refinement
at cutoff 33.

### Construction comparisons

Compared the default and classic Chebfun3 constructors with Chebfun3t for
`x^2+y^2+z^2`, `exp(x*y*z)`, `cos(x+z)+sin(x*y*z)`,
`1/(1+x^2+y^2+z^2)`, and `tanh(3*(x+y+z))`. The Julia handles used
`mexp` and `mtanh`. Tucker ranks and lengths matched for all five
functions in both constructors. With MATLAB's FFTW, Chebfun3t sizes
also matched all five single-thread R2025a constructions. All 15
evaluations at `(0.1,-0.3,0.7)` agreed with a maximum absolute error of
approximately 1.11e-15.
With default FFTW, the trigonometric Chebfun3t case gave size 14×14×14
while MATLAB gave 14×14×15. The Chebfun3t tanh case gave 72×75×76 while
MATLAB gave 72×75×75. Both size differences disappear with MATLAB's FFTW.

The exponential constructor samples grids of size 17, 23, and 33 in
each direction. Points and values agree exactly at each size. The 17-
and 23-point transforms agree. At 33 points, all 35937 entries of the
first unfolding transform in the 16-thread MATLAB run can be reproduced
by splitting the 1089 columns into 64 groups of 17 and one extra column.
Each group uses one batch of 16 and one single transform. MATLAB started
with `-singleCompThread` instead matches Julia's 1088-column batch plus
one single transform exactly.
The resulting Chebfun3t size is 14×15×14 in both, compared with 14×14×14
in the 16-thread run. The extra coefficient comes from the noise-level
tail.

### Periodic compose check

The periodic `compose(F, g)` check is MATLAB `pass(28)`. Both implementations
produce lengths 5, 9, and 9 for `F`, `h`, and `h_true`. The norm of
`h - h_true` was 9.99097572755932e-16 in MATLAB, 3.37027915943248e-15 in
Julia with default FFTW, and 3.49561087236952e-15 in Julia using MATLAB's
FFTW, against the unchanged tolerance of `10*eps()`.

The 17-point input samples, the stored Fourier coefficients of `F`, and
the evaluated curve on the 16- and 17-point grids agree exactly. The
coefficients of `h_true` agree exactly with MATLAB's FFTW. The first
difference is in the construction of the Tucker factors of
`g = chebfun3((x,y,z) -> x^2+y^2+z^2)`. The three 17×2 input fiber
matrices `Uf`, `Vf`, and `Wf` agree element for element.
Julia's thin QR factors differ in 33, 33, and 28 of 34 entries
respectively, by up to 7.8e-16. OpenBLAS `geqrf`/`orgqr` also differs.
A diagnostic run of the same two LAPACK routines from MATLAB's MKL with those
exact inputs reproduces all 102 entries. The first DEIM pivot is the index
of the largest absolute value in the first column of Q. For the x mode,
the endpoint values have hex words `bfd2394d27497b90` and
`bfd2394d27497b91` in MATLAB, and `bfd2394d27497b94` and
`bfd2394d27497b93` in Julia. The first pivot changes from 17 to 1 in all
three modes. The selected tensor values are identical by symmetry. The
solves yield different cores (maximum difference 1.95e-18), and the
scaled factor coefficients differ by up to
4.97e-14. The paired Tucker contractions then differ by up to 3.33e-15 at
the 16-point grid used by the periodic constructor. Replacing only the QR
calls in the diagnostic constructor with MATLAB's MKL QR restores all
three sets of DEIM pivots and brings the compose norm to 8.09e-16 with
default FFTW and 6.43e-16 with MATLAB's FFTW. The test marks just this
assertion broken at the original tolerance.

## Deviations from MATLAB and why

* **minandmax3 / max3 / min3 / norm(f, Inf)**: MATLAB uses `fmincon` (Optimization
  Toolbox, installed here) and falls back to `fminsearch`; both are proprietary.
  The port uses the fminsearch branch of minandmax3.m with a Nelder-Mead
  (`_chebfun3_fminsearch`) written from Lagarias et al. (1998) and MATLAB's
  documented defaults (it accepts complex objective values like MATLAB:
  comparisons by real part, MATLAB complex sort), followed by the same Newton
  polishing.  The results agree with MATLAB to the test tolerances; in
  test_norm the complex `norm(f, 'inf')` check uses the tolerance 0.004 that the
  MATLAB test itself prescribes when the Optimization Toolbox is absent.
* **Random initial indices of chebfun3f**: MATLAB seeds `rng(16051821+restarts,
  'twister')` and calls `randi`.  `src/chebfun3/mt19937.jl` implements MT19937
  (init_genrand, genrand_res53) from the published reference algorithm; MATLAB's
  `randi(k)` equals `floor(rand*k)+1` (verified against R2025a).  The global
  Julia RNG is not touched.
* **Function handles**: Julia functions are evaluated pointwise, so MATLAB's
  `vectorize` flag only selects the MATLAB code path (loops, 20^3-point sample
  test) and the vector check never fails for pointwise functions.
* **MATLAB quirks reproduced on purpose**: `if (size(A) ~= size(B))` (true only if
  all dimensions differ) in feval's matrix case and in `evaluate`; the 3D
  `any(max(...))` semantics of the private sampleTest for unvectorised ops;
  chebfun3t/feval maps the points again in its generic tensor branch (as MATLAB);
  `pivotValue` / skeleton placeholders of completeACA2D/3D.
* **chebfun3v/roots** calls `roots(f, g, h)` on chebfun3 objects like MATLAB; no
  such method exists in MATLAB Chebfun either (errors).
* **Plotting**: data only, as `plotData`, `sliceData`, `isosurfaceData`,
  `scanData`, `surfData`, `coreplotData`, `plotcoeffsData` (ChebFun3 and
  ChebFun3t), `quiver3Data` (ChebFun3v): each returns the grids/values/slice
  positions MATLAB passes to its graphics primitives; GUI sliders are not ported
  (the GUI variants return the initial state).
* Not ported: `compressed_plus` / `hosv` (an unused subfunction of plus.m).

## Notes for users

* `chebfun3(op, dom, "classic")` selects the slice-Tucker constructor;
  `"fiberDim", k` is used only by it.
* For handles built from other chebfun3 objects use a VecOp:
  `chebfun3(VecOp((x,y,z) -> g(x,y,z) .* h(x,y,z)))`.
