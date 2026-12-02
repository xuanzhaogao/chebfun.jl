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

## Test results (main merged at fbf3318, with chebfun2; Julia 1.13, OPENBLAS_NUM_THREADS=1)

All 82 + 29 + 7 = 118 MATLAB test files are ported (one Julia file each).

| directory | files | pass | fail | broken |
|---|---|---|---|---|
| test/chebfun3  | 82 | 838 | 0 | 1 |
| test/chebfun3v | 29 | 158 | 0 | 1 |
| test/chebfun3t |  7 |  91 | 0 | 0 |

With chebfun2 merged, all checks that needed chebfun2 (sum along one
dimension, slices `f(x,:,:)`, squeeze/restrict to 2D, max/min/mean/std along a
dimension, mtimes with chebfun/chebfun2, integral2, compose with
chebfun2/chebfun2v, composition with chebfun2 / chebfun2v arguments) pass.  The
two remaining broken checks need **spherefun** (spherefunv, spherefun):
chebfun3/test_subsref and chebfun3v/test_subsref (marked `# needs spherefun`).
The chebfun3 code tests chebfun2/spherefun types by name (`_c3isa(x, :SphereFunv)`),
so nothing needs changing when spherefun is merged.

Tests that use `cheb.xyz` / `cheb.gallery3` (cheb component) inline the
corresponding chebfun3 constructions.

## Comparison with MATLAB (tools/compare/cases_chebfun3.jl, 53 cases)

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
* chebfun3t sizes: 14x14x14 vs 14x14x15 (cos(x+z)+sin(xyz)) and 14x15x14 vs
  14x14x14 (exp(xyz)): same noise-level chop effect.  Traced bitwise against
  MATLAB's chebfun3.vals2coeffs (17x17x17 samples): the samples and every
  unfold/fold are bit-identical; the 1D transforms differ because MATLAB's
  `fft`/`ifft` of a real matrix with k >= 4 columns transforms the first
  4*floor(k/4) columns with one batched FFTW plan (results differ in the last
  bits from single-column transforms) and only the remaining k mod 4 columns one
  at a time; compat's mfft/mifft transform every column separately (see the
  request below).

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

## Requests to other components / integrator

* **compat/fft (performance)**: `vals2coeffs(ChebTech2, matrix)` -> `mifft`
  creates and destroys an FFTW plan per column; large chebfun3t constructions
  (e.g. `chebfun3t(1/(1+x^2y^2z^2), [-2,2]^3)`, 261x265x263 coefficients, same
  size as MATLAB) take ~110 s and 82 GiB of allocations vs 23 s in MATLAB.  Reusing
  one plan per column length inside `mfft`/`mifft` for a matrix (keeping the
  column-by-column transform) would fix it.
* **compat/fft (parity)**: MATLAB's `fft`/`ifft` of a real n x k matrix, k >= 4,
  is bit-identical (with MATLAB's FFTW library) to one `fftw_plan_many_dft_r2c`
  (or c2c) plan with howmany = 4*floor(k/4), stride 1, dist n, for the first
  4*floor(k/4) columns, plus single-column transforms for the remaining
  k mod 4 columns (checked for n = 32, k = 1..12 and k = 289: patterns
  `k=4: bbbb`, `k=5: bbbbs`, `k=8: bbbbbbbb`, `k=11: bbbbbbbb=ss` (b: equals the batched plan only, s: equals the single-column transform only, =: both), ...; for
  k < 4 every column is single).  mfft/mifft currently transform every column
  separately, which differs in the last bits for k >= 4.  This is why
  chebfun3/chebfun3t vals2coeffs (unfoldings with 289 columns) differ from
  MATLAB at n = 17.

## Notes for users

* `chebfun3(op, dom, "classic")` selects the slice-Tucker constructor;
  `"fiberDim", k` is used only by it.
* For handles built from other chebfun3 objects use a VecOp:
  `chebfun3(VecOp((x,y,z) -> g(x,y,z) .* h(x,y,z)))`.
