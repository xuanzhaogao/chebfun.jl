# Chebfun.jl: design and porting conventions

Chebfun.jl is a faithful, function-by-function port of MATLAB Chebfun
(source in `../chebfun`, test suite in `../chebfun/tests`).  The goal is that
**every MATLAB function has a Julia counterpart with the same algorithm, so that
it reaches the same accuracy**.  Ported tests use the same tolerances as the
MATLAB tests.  Do not swap in a different algorithm, even a "better" one; port
the MATLAB algorithm line by line.

Read this whole file before porting anything.

## 1. Layout

```
src/Chebfun.jl            module: imports, includes components in order
src/compat/               MATLAB-semantics helpers (MStruct, errors, mround, ...)
src/types_core.jl         core struct definitions (OneFun ... ChebFun)
src/pref/                 ChebfunPref
src/<component>/types.jl  (optional) struct definitions of the component
src/<component>/include.jl  list of the component's source files + exports
ext/ChebfunPlotsExt/      MATLAB-style graphics, plotting data, and recipes
test/runtests.jl          runs test/<component>/runtests.jl for all components
test/<component>/test_<name>.jl   one file per MATLAB test file
```

Components (directory, MATLAB sources):

| component  | MATLAB sources |
|------------|----------------|
| toplevel   | top-level `chebfun/*.m` that do not need chebfun objects (chebpts, legpts, jacpts, cheb2leg, ...) and ones that do (chebpoly, aaa, minimax, ...) |
| chebtech   | @chebtech, @chebtech1, @chebtech2 |
| trigtech   | @trigtech |
| singfun    | @singfun |
| classicfun | @fun, @onefun, @smoothfun, @classicfun, @bndfun, @unbndfun, @mapping |
| deltafun   | @deltafun |
| chebfun    | @chebfun, @domain, @chebfunpref (rest), @chebpref |
| linop      | @linop, @chebmatrix, @opDiscretization, @chebcolloc, @chebcolloc1, @chebcolloc2, @ultraS, @trigcolloc, @trigspec, @valsDiscretization, @coeffsDiscretization, @blockFunction, @blockCoeff, @linBlock, @operatorBlock, @functionalBlock, @linopConstraint, @chebdouble |
| chebop     | group *ad*: @adchebfun, @treeVar, @stringParser (src/chebop/ad/, types_ad.jl, include_ad.jl); group *chebop*: @chebop, @chebfun ode/pde methods (src/chebop/chebop/, types_chebop.jl, include_chebop.jl, src/chebfun/ode/, src/chebfun/include_ode.jl). @cheboppref is in linop. |
| chebfun2   | @separableApprox, @chebfun2, @chebfun2v, @adchebfun2 |
| chebfun3   | @chebfun3, @chebfun3v, @chebfun3t |
| spherefun  | @spherefun, @spherefunv |
| diskfun    | @diskfun, @diskfunv |
| ballfun    | @ballfun, @ballfunv |
| spin       | @spinoperator, @spinop, @spinop2, @spinop3, @spinopsphere, @spinpref*, @spinscheme, @expinteg, @imex, spin*.m |
| chebop2    | @chebop2 |
| cheb       | +cheb package (cheb.gallery, ...) |
| plotting   | Plotting methods and recipes in `ext/ChebfunPlotsExt/` |

GUI code (@chebgui*, chebguiDemos) is not ported.

**Ownership:** when working on a component, only create/edit files in
`src/<component>/` and `test/<component>/`.  If you need a change in another
component (a missing method, a bug), write the method in *your* component
only if it is clearly yours; otherwise note it in your final report
(`NOTES-<component>.md`) instead of editing another component's files.  The
infrastructure files (`src/compat`, `src/types_core.jl`, `src/pref`,
`src/Chebfun.jl`, `src/exports.jl`) are owned by the integrator; ask (in your
report) for changes rather than editing them, except for adding *new* helper
functions in a new file `src/compat/extra_<component>.jl`, which you must
then include from your own `include.jl`.

Method overwriting is an error during precompilation: never define the same
method (same name and signature) twice in the package.  Before adding a
helper, `grep -rn "function name\|^name(" src/` to check it does not exist.

## 1b. Round 2: the @chebfun groups

The @chebfun class (299 files) is ported by groups.  Each group owns the Julia
files for its MATLAB files, in `src/chebfun/<group>/` (included from
`src/chebfun/include_<group>.jl`; the vertical-slice files `src/chebfun/core.jl`,
`arith.jl`, `calculus.jl` belong to the groups core, arith and calculus, which may
rewrite or empty them).  Tests: for each owned MATLAB file `X.m` with a test
`tests/chebfun/test_X.m`, port it to `test/chebfun/test_X.jl`, plus the extra
tests listed.  Chebfun-dependent top-level functions go in the group's directory too.
A method for a MATLAB file you do not own: do not write it; call it (it will exist
after the merge) and list it in your notes.  Private helpers: prefix `_<file>_`.

**core** — @chebfun: chebfun, constructor, define, defineInterval, definePoint, feval, subsref, subsasgn, end, get, horzcat, vertcat, cat, merge, overlap, restrict, join, newDomain, tweakDomain, domain, domainCheck, addBreaks, addBreaksAtRoots, getRootsForBreaks, getValuesAtBreakpoints, thresholdBreakpointValues, resetPointValues, tolUnion, tolUnique, whichInterval, update, changeTech, sample, simplify, truncate.
Extra chebfun tests: constructor_basic constructor_basic_periodic constructor_equi constructor_inputs constructor_inputs_periodic constructor_singfun constructor_splitting constructor_turbo constructor_unbndfun doubleLength nodots vectorCheck trigcasting.
Top-level: splitting sing blowup resampling trigdouble chebfunroot; the rest of @chebfunpref and @chebpref; tests: tests/chebpref/test_chebfunpref, tests/misc/test_{blowup,splitting}.

**struct** — @chebfun: dimCheck, numColumns, length, size, isempty, ishappy, hscale, vscale, isequal, isfinite, isinf, isnan, isreal, issing, iszero, isdelta, isQuasi, isPeriodicTech, transpose, ctranspose, extractColumns, assignColumns, mat2cell, num2cell, cheb2cell, cell2quasi, cheb2quasi, quasi2cheb, repmat, permute, display, disp, dispData, fliplr, flipud, jump, removeDeltas, dirac, logical, deriv, why, chebtune, measure.
Extra chebfun tests: deltaOps points.
Top-level: quasimatrix chebvar isSubset; @domain; tests: tests/domain/*, tests/misc/test_{isSubset,chebvar}.
Audio sampling with `sound` also lives in this group.

**arith** — @chebfun: abs, acos, acosd, acosh, acot, acotd, acoth, acsc, acscd, acsch, asec, asecd, asech, asin, asind, asinh, atan, atand, atanh, atan2, atan2d, cos, cosd, cosh, cot, cotd, coth, csc, cscd, csch, sec, secd, sech, sin, sind, sinh, tan, tand, tanh, sinc, exp, expm1, log, log10, log1p, log2, reallog, realpow, realsqrt, sqrt, power, mpower, pow2, nextpow2, plus, minus, uminus, uplus, times, mtimes, rdivide, ldivide, compose, sign, ceil, floor, fix, round, mod, rem, angle, real, imag, conj, complex, hypot, besselh, besseli, besselj, besselk, bessely, airy, erf, erfc, erfcinv, erfcx, erfinv, gamma, ellipj, ellipke, heaviside, nchoosek, max, min, minandmax, cummax, cummin, and, or, not, xor, eq, ne, lt, le, gt, ge, any, all, unwrap.
Extra chebfun tests: besselyk compose_binary compose_chebfuns compose_unary erfX splitting_abs trig.

**calculus** — @chebfun: sum, cumsum, cumprod, prod, diff, integral, quad, roots, norm, normest, mean, std, var, cov, innerProduct, conv, circconv, arcLength, fracDiff, fracInt, fred, volt, chebcoeffs, chebpoly, legcoeffs, jaccoeffs, trigcoeffs, dct, dst, idct, idst, dlt, idlt, ndct, nufft, inufft, nufft2 (these ten static transforms are already ported as `chebfun_dct` etc. in src/toplevel; only verify), poly, polyval, polyfit, polyfitL1, range, residue, find, kron, diag, fzero, normal.
Extra chebfun tests: arclength fracCalc ultracoeffs.
Top-level: chebpoly legpoly jacpoly hermpoly lagpoly ultrapoly trigpoly lebesgue fov gridsample; tests: tests/misc/test_{chebpoly,legpoly,jacpoly,hermpoly,lagpoly,ultrapoly,lebesgue,fov}.

**linalg** — @chebfun: qr, svd, null, orth, pinv, rank, cond, lu, inv, mldivide, mrdivide, subspace, gmres, expm, eigs, interp1, spline, pchip, lagrange, vander.
Extra chebfun tests: chebfun_lu kronOp.
Top-level: randnfun gpr smoothie conformal conformal2; tests: tests/misc/test_{randnfun,gpr,smoothie,conformal,conformal2}.

**approx** — @chebfun: remez, cf, chebpade, trigpade, trigremez.
Extra chebfun tests: aaa aaatrig trigratinterp.
Top-level: aaa aaatrig minimax ratinterp trigratinterp; tests: tests/misc/test_{minimax,ratinterp}.

**ode** — @chebfun: bvp4c, bvp5c, ode113, ode15s, ode45, ode78, ode89, odesol, constructODEsol, pde15s, pde23t, pdeSolve, deflationFun, quantumstates.
Extra chebfun tests: ivp.
Top-level: pdeset (with the chebop round: quantumstates, pde15s); tests: tests/misc/test_{pde15s,quantumstates}.

**plotting** — @chebfun: area, plot, plot3, plotData, plotcoeffs, arrowplot, chebellipseplot, comet, comet3, cylinder, fill, loglog, mesh, movie, parsePlotStyle, plotregion, semilogx, semilogy, spy, surf, surface, surfc, waterfall.
Extra chebfun tests: plot_xylim.
Top-level: chebpolyplot, phaseplot, chebsnake, the drawing forms of cheblogo and
scribble2, explain, and related functions. Plotting tests live under
`test/plotting/`. `test/misc/` covers the numerical constructors `scribble`,
`scribble2`, and `cheblogo`.

## 1c. Plotting extension

`using Chebfun` loads the numerical package. `using Plots` also activates
`ChebfunPlotsExt` by loading its two weak dependencies, RecipesBase and
PlotUtils. Load both weak dependencies directly to work with the graphics
data and recipes without a renderer. The BallFun surface recipes use
PlotUtils to apply the active color gradient.

`Chebfun.plot(f)` builds MATLAB-style axes. `Plots.plot(f)` uses a recipe to
render the same graphics, and `Plots.plot(Chebfun.plot(f))` renders the
recorded axes. Chebfun declares its plotting generics in
`src/plotting_api.jl`, and the extension imports and adds their methods.
`plot`, `surface`, `contour`, `contourf`, `quiver`, and `spy` are qualified
as `Chebfun.<name>` for data or `Plots.<name>` for rendering where the backend
provides the corresponding function. Qualify other shared names when
importing multiple plotting packages. `ChebAxes` and `TreeVarPlot` are public
abstract types with concrete data representations and constructors in the
extension.

Use `Chebfun.fillplot(x, y, c, ...)` when a filled-region plot starts with
numeric coordinates. `Base.fill` also accepts a leading `ChebAxes` or a
pair of Chebfun curves for plotting.

The extension implements filled-area sampling. `Chebfun.area(f)` and
`Chebfun.area(f, g)` return the existing `(x, y)` plot samples. Core
retains contour extraction for numerical roots, the numerical returns of
`scribble`, `scribble2`, and `cheblogo`, and `sound` audio sampling. With
`nargout=0`, `scribble2` and `cheblogo` delegate drawing to the extension.
`quantumstates` computes eigenstates in core and calls the extension when
plotting is available.

Run the recipe and graphics tests with
`julia --project=. -e 'using Pkg; Pkg.test(; test_args=["plotting"])'`.
The plotting runner uses an active extension or loads both weak dependencies
from the test environment. If neither route is available, it reports a skip.
Individual plotting test files use the same setup. In an environment with
Chebfun and Plots, load Plots before including the runner or an individual
plotting test. The optional GR pixel checks require Plots on the test load path.

## 2. Naming

* MATLAB class `foo` -> Julia type in CamelCase with compound words
  capitalised: `ChebTech1`, `ChebTech2`, `TrigTech`, `SingFun`, `BndFun`,
  `UnbndFun`, `DeltaFun`, `ChebFun`, `ChebFun2`, `ChebFun2v`, `ChebFun3`,
  `SphereFun`, `DiskFun`, `BallFun`, `ChebOp`, `LinOp`, `ChebMatrix`,
  `ChebOp2`, `SpinOp`, ...  Abstract classes: `OneFun`, `SmoothFun`,
  `ChebTech`, `Fun`, `ClassicFun`, `SeparableApprox`, ...
  (The type is not called `Chebfun` because that is the module name.)
* The MATLAB *constructor* is a lowercase function with the MATLAB name and
  MATLAB semantics: `chebfun(...)`, `chebtech2(op, data, pref)`,
  `bndfun(op, data, pref)`, `chebfun2(...)`, `chebop(...)`.  The CamelCase
  type constructor is the raw field constructor.
* MATLAB methods keep their MATLAB names (`roots`, `minandmax`, `restrict`,
  `standardChop`, `chebcoeffs`, `happinessCheck`, ...).  Where a Julia Base /
  LinearAlgebra function has the same meaning, extend it (`sum`, `cumsum`,
  `diff`, `abs`, `sin`, `real`, `norm`, `qr`, `svd`, `length`, `size`, ...);
  most are imported at the top of `src/Chebfun.jl`; otherwise define it
  qualified (`Base.foo(f::ChebFun) = ...`).
* MATLAB static methods `cls.meth(args)` -> `meth(::Type{Cls}, args)` when the
  name is shared by several classes and dispatch on the class is natural
  (`chebpts(ChebTech2, n)`, `vals2coeffs(ChebTech2, v)`, `make(BndFun, ...)`,
  `createMap(BndFun, dom)`), or `cls_meth(args)` (lowercase class prefix)
  for one-off static helpers (`chebfun_getValuesAtBreakpoints`,
  `chebfunpref_setDefaults`, `chebfun2_outerProduct`).  Instance calls of
  static methods (`f.vals2coeffs(v)`) become `vals2coeffs(typeof(f), v)`.
* `max`/`min`: MATLAB `max(f)` (global max) -> `maximum(f)`,
  `[y, x] = max(f)` -> `findmax(f)` returning `(y, x)`; `max(f, g)` stays
  `max(f, g)` (pointwise).  Same for min.  `minandmax(f)` returns
  `(vals, pos)`.
* `feval(f, x)` -> `feval(f, x)` **and** call syntax `f(x)`.

MATLAB package `+cheb` maps to the exported Julia submodule `cheb`, so
`cheb.gallery("sinefun1")` uses the same qualified name in both languages.
The coordinate helpers return their values directly or as tuples, such as
`x, y = cheb.xy()`.

## 3. Data model

* All class types are `mutable struct`s.  **MATLAB objects have value
  semantics.**  Every ported method that assigns a field of an argument must
  first copy it: `f = copy(f); f.coeffs = ...` (`copy` is a shallow
  field-by-field copy, defined via `shallowcopy`).  Never mutate an array that
  belongs to an argument in place (`f.coeffs[1,:] .= ...`) -- copy the array
  first or build a new one.
* Numeric data fields (`coeffs`, `values`, `pointValues`, `deltaMag`) are
  `NumMat = Union{Matrix{Float64}, Matrix{ComplexF64}}` (n x m, one column
  per column of an array-valued function).  Assigning any number / vector /
  matrix normalises it (`floatmat`): vectors become n x 1, complex data with
  zero imaginary part is narrowed to real (MATLAB does this after
  arithmetic).
* **MATLAB row vectors are 1 x m `Matrix`** in ported code whenever they take
  part in implicit expansion with n x m matrices (vscale, epslevel, tol,
  lval/rval results, sum of a chebtech, ...).  Julia broadcasting of a 1 x m
  matrix with an n x m matrix matches MATLAB's implicit expansion exactly.
  MATLAB column vectors are `Vector`s (or n x 1 matrices).  Helpers:
  `rowmat`, `colmat`, `colvec`, `floatmat`.
* MATLAB structs (`data`, `pref` sub-structs, options) are `MStruct`
  (Dict-backed, `s.field` syntax, `isfield`, `rmfield`, `copy`).  MStruct is a
  reference type: copy before modifying an argument.
* Preferences: `chebfunpref()` returns a `ChebfunPref` (a copy of the current
  defaults).  `pref.splitting`, `pref.chebfuneps` (tech prefs are found
  automatically), `pref.techPrefs.maxLength = n` all work as in MATLAB.
  `pref.tech` is a Julia type (`ChebTech2`, `TrigTech`, ...).  Tech prefs:
  `techPref(ChebTech2)` / `techPref(T, prefOrStruct)` return an MStruct.
  `chebfunpref_setDefaults(:splitting, true)` and
  `chebfunpref_setDefaults("factory")`.
* Empty objects: `ChebTech2()` (0x0 coeffs), `BndFun(Float64[], nothing,
  nothing)`, `ChebFun()`.  `isempty` works on all of them.
* A MATLAB chebfun *array* (quasimatrix, `numel(f) > 1`) is a `Quasimatrix`
  holding `columns::Vector{ChebFun}`.  Use `numel(F)`; methods that loop over
  `F(k)` in MATLAB loop over `F.columns[k]`.  A ChebFun with several columns
  in one object (array-valued) is a single `ChebFun`.

## 4. Function handles

MATLAB evaluates function handles on whole vectors (`feval(op, x)`).  In
Julia:

* A user-supplied function (`x -> exp(x)*sin(5x)`) is evaluated
  **pointwise**.  If it returns a vector/tuple of length m per point, the
  function is array-valued (n x m).
* `VecOp(f)` marks a *vectorised* op: `f(x::Vector)` returns a Vector or n x m
  Matrix.  Use it in ported internal code where MATLAB builds handles like
  `@(x) feval(f, x) .* feval(g, x)`: write
  `VecOp(x -> feval_mat(f, x) .* feval_mat(g, x))`.
* `evalop(op, x)` evaluates any op at a column of points and always returns an
  n x m Matrix (the replacement for MATLAB `feval(op, x)` inside
  constructors/refinement).  `feval_mat(f, x)` evaluates a chebfun object and
  returns an n x m Matrix.
* `applyelem(op, V)` applies a scalar function elementwise to an array (or
  calls a VecOp on it).  `opcompose(op, map)` builds `x -> op(map(x))`
  keeping vectorisation.
* MATLAB `{values, coeffs}` cell inputs to tech constructors ->
  `ValsCoeffs(values_or_nothing, coeffs)`.
* MATLAB `isnumeric(op)` -> `isnumeric_op(op)`.

## 5. MATLAB -> Julia pitfalls (all of these have caused real bugs)

1. `round` ties: MATLAB rounds half away from zero.  **Always use
   `mround(x)`** (or `mround(Int, x)`); never Julia's `round`.
2. `norm(A)` of a matrix: MATLAB = 2-norm, `norm(A, inf)` = max row sum.
   Julia `norm(A)` = Frobenius.  Use `mnorm(A, p)` whenever the argument may
   be a matrix.  `norm(v, Inf)` on vectors is fine.
3. Reductions on matrices: MATLAB `sum(A)`, `max(A)`, `min(A)`, `prod(A)`,
   `mean(A)`, `any(A)`, `all(A)`, `cumsum(A)` work column-wise (first
   non-singleton dim) and reduce a row vector to a scalar.  Julia reduces
   everything.  Use `msum`, `mmax`, `mmin`, `mprod`, `mmean`, `many`, `mall`,
   `mcumsum` (exact MATLAB default-dimension semantics) or pass `dims=1`.
4. NaNs: MATLAB `max/min` ignore NaN; Julia propagates.  Use `mmax`, `mmin`
   (elementwise 2-arg and default-dim 1-arg), `mmaximum`, `mfindmax`.
5. Complex sort: MATLAB sorts complex numbers by `abs`, then `angle`.  Use
   `msort`/`msortperm`.  `unique` in MATLAB sorts: use `munique`.
6. Out-of-domain elementary functions return complex in MATLAB:
   `sqrt(-1)`, `log(-1)`, `acos(2)`, `(-8)^(1/3)`.  Use `msqrt`, `mlog`,
   `mlog2`, `mlog10`, `mlog1p`, `macos`, `masin`, `matanh`, `macosh`,
   `mpower`.
7. `if A` with an array `A` in MATLAB is true iff A is nonempty and all
   entries are nonzero: use `mtrue(A)`.
8. Indices must be `Int` in Julia (`floor(Int, n/2)`, `Int(x)`), ranges with
   negative steps work the same (`n:-1:1`), `end` works the same.
   `x(:)` -> `vec(x)`, `x.'` -> `transpose(x)` / `permutedims(x)`,
   `x'` -> `x'` (adjoint), `A(:, k)` returns a Vector in Julia (use `A[:, k:k]`
   to keep a matrix), `zeros(n, 1)` is a Matrix, `zeros(n)` a Vector.
9. FFTs: NEVER call FFTW.jl (`fft`, `ifft`, `rfft`, `bfft`, ...) directly.
   Use `mfft(x[, n[, dim]])` and `mifft(x[, n[, dim]][, "symmetric"])`
   (src/compat/fft.jl), which follow MATLAB's transform conventions: real
   input -> r2c, conjugate-symmetric inverse -> c2r with real output, division
   by n after the transform, default dim = first non-singleton, `fft(x, n)`
   padding/truncation. Do not wrap real data in `complex(...)` before
   transforming because the c2c transform gives different bits.
   External FFTW libraries selected through `use_fftw_library(path)` or
   `CHEBFUN_FFTW_LIBRARY` follow single-thread R2025a matrix batching.
   One batched plan handles the largest multiple of four columns, and each
   remaining column is transformed separately. Multithreaded MATLAB can group
   columns differently. Julia's bundled FFTW uses per-column plans, including
   when selected explicitly by path.
   On the Flatiron cluster, `/lib64/libfftw3.so.3` (`fftw-3.3.8-sse2-avx`)
   is the simplest backend for MATLAB parity. Set
   `CHEBFUN_FFTW_LIBRARY=/lib64/libfftw3.so.3` before starting Julia or call
   `use_fftw_library("/lib64/libfftw3.so.3")`. This build matched native
   single-thread R2025a bit for bit in vector, matrix, and Chebfun3 tensor
   probes. MATLAB's `libmwfftw3` is another validated backend.
10. MATLAB `A\b` = Julia `A\b` (square: LU; rectangular: least squares).
    `eig(A)` -> `eigvals(A)` / `eigen(A)`; ordering is LAPACK's in both.
11. MATLAB `linspace` -> `linspace(a, b, n)` (provided, MATLAB rounding).
12. `max(a, [], 2)` -> `mmaxdim(a, 2)`.  `[~, idx] = sort(x)` ->
    `msortperm(x)`.  `find(x, 1, 'last')` -> `findlast(x)`.
13. `isreal` in MATLAB is a storage test; in Julia it is a value test.  Use
    `isreal(x)` (value test) -- that is what MATLAB code effectively relies on
    because MATLAB narrows complex results with zero imaginary part.
14. MATLAB `eps` -> `eps()`; `eps(x)` same.  `pi`, `Inf`, `NaN` same.
    `1i` -> `im`.
15. `mod`, `rem` behave the same; `fix` -> `fix` (provided) or `trunc`.
16. `nargin` default arguments -> Julia default/optional args or `nothing`.
    MATLAB `isempty(x)` checks on optional args -> `x === nothing ||
    isempty(x)` (`_isemptyval(x)`).
17. Strings: `strcmpi(a, 'b')` -> `lowercase(a) == "b"`.  Accept both
    `String` and `Symbol` for option names.
18. `warning('off', id)` etc.: see `src/compat/errors.jl`
    (`cheb_warn`, `warning_off`, `warning_on`, `lastwarn`,
    `with_warnings_off`).  `error(id, msg)` -> `cheb_error(id, msg)` which
    throws `ChebfunError(identifier, message)`.
19. Random numbers: Julia's RNG differs from MATLAB's; `seedRNG(k)` ->
    `Random.seed!(k)`.  Tests must not depend on the exact random values.
20. MATLAB integer-valued doubles: keep loop counters and sizes as `Int`.
21. `persistent` variables -> module-level `const` `Ref`s.
22. `inputname`, `evalin`, `eval` of strings: avoid; MATLAB string
    function inputs (`chebfun('sin(x)')`) are not supported unless trivial.
23. Float scalar with a range: `14.3 .- (0:M-1)`, `0.5 .* (1:n)` etc. stay
    lazy `StepRangeLen`s computed in extended precision (TwicePrecision), so
    elements differ from MATLAB in the last bit.  `collect` the range first:
    `14.3 .- collect(0:M-1)`.  (Integer ranges with integer ops are fine.)
24. Integer inputs: MATLAB numbers are always doubles, Julia callers may pass
    `Int`s, and integer arithmetic differs (`2^-1` throws, `Int` overflow,
    integer-only method paths).  `float()` numeric arguments at the entry of
    numeric routines (e.g. `gammaratio(3, 0.5)` must work).  Julia's
    `besselj` with a negative non-integer order differs from MATLAB by ~1e-13
    (acceptable; note it in the test if a tolerance must be loosened).
25. Run Julia with `OPENBLAS_NUM_THREADS=1`: the node is shared and threaded
    BLAS is much slower there (a 365x365 `eigen` took 26 s threaded).
26. Complex infinities: `-im*Inf` is `NaN - Inf*im` in Julia (0*Inf); write
    `complex(0.0, -Inf)`.  Complex division by zero also differs from MATLAB
    (`(1+im)/0` gives NaNs in Julia).  The `m*` helpers (`macos`, `masin`,
    `matanh`, `mlog2`, ...) reproduce MATLAB's branch sides for real inputs
    outside the real domain (`acos(2) = +1.317i`); never call `acos(complex(x))`
    directly for that.
27. Powers: MATLAB `x.^p` for real `x` equals libm `pow` bit for bit; Julia's
    `^` does not, and literal integer powers are rewritten (`x^-2` is
    `inv(x)^2`, `x^3` is `x*x*x`).  Use `mpower(x, p)` for MATLAB `.^` in
    numerical code where the last bit can matter (sample points, exponents,
    adaptive tests); `x^2` is safe (always exact rounding of x*x).

    `mpower` can differ from R2025a in component signs when intermediates
    underflow or overflow, for example with `complex(1e-290, -1e-154)^(-2.5)`,
    `(-1e-208)^(-1.5)`, or `(-4 - 0.5im)^(1e308 + 1e308im)`. Near-unit
    complex bases can also differ in tiny imaginary residues and therefore
    in real versus complex storage. For example,
    `complex(-0.6795213364376137, -0.7336557457868366)^im` rounds to a real
    result here while MATLAB retains an imaginary part near `-2.82e-16`.

28. Elementary functions: MATLAB's real `exp, log, log1p, expm1, sinh,
    cosh, tanh, asinh, acosh, atanh, asin, acos, atan, tan, sqrt` and `.^`
    are bit-identical to openlibm (fdlibm); Julia's native ones differ in
    the last bit for 10-25% of arguments.  In Chebfun's own numerical code
    use the `m*` helpers (`mexp, mlog, mlog1p, mexpm1, msinh, mcosh, mtanh,
    masinh, macosh, matanh, masin, macos, matan, mtan, msqrt, mpower`),
    which use openlibm for real arguments (and MATLAB's complex results
    outside the real domain).  In particular `exp(f::ChebFun)` etc. must
    compose with `mexp`, so that sampled values (and hence lengths) equal
    MATLAB's.  MATLAB's `sin, cos, log2, log10` match neither openlibm nor
    correct rounding; Julia's are used.
29. Summation order: MATLAB's `sum` of a column adds sequentially for
    n <= 43 and with four interleaved accumulators for larger n; Julia's
    `sum` is pairwise.  Use `msum` (and `mmean`), which reproduce MATLAB's
    order, for sums in numerical code.  Matrix and dot products go to BLAS
    (MKL in MATLAB, OpenBLAS here) and cannot be matched bit for bit; the
    same holds for LAPACK (eig, qr, svd) results.

## 6. Multiple outputs (nargout)

* If a MATLAB function's behaviour does not depend on `nargout`, return all
  outputs as a tuple only when there is more than one *commonly used* output;
  Julia allows partial destructuring (`x, w = legpts(n)` works when `legpts`
  returns `(x, w, v)`).
* If the behaviour or cost depends on `nargout` (e.g. `[x, w] = chebpts(n)`
  vs `x = chebpts(n)`, `roots` with extra outputs, `qr` returning Q only),
  add a keyword `nargout::Int=1` and return a tuple when `nargout > 1`.
  Example: `x = chebpts(10)`, `x, w = chebpts(10; nargout=2)`.
* Where Base has a matching split, use it (`maximum`/`findmax`,
  `svdvals`/`svd`, `eigvals`/`eigen`).
* Document the convention in the docstring of each function.

## 6b. Signatures and options

* **Mirror MATLAB signatures positionally.**  A MATLAB method
  `out = foo(f, g, n, 'opt', val)` becomes `foo(f, g, n, "opt", val)`
  in Julia, with optional trailing arguments as optional positional
  arguments.  MATLAB option strings / name-value pairs are passed as strings
  (`roots(f, "all")`, `chebfun(op, [0, 1], "splitting", "on")`,
  `max(f, "local")`); accept `Symbol`s too.  Keyword-argument conveniences
  may be added *in addition*.  This lets independently ported components call
  each other exactly as the MATLAB code does.
* A MATLAB `[]` placeholder argument -> `nothing` (also accept an empty
  array).
* MATLAB `dim` arguments stay positional: `sum(f, 2)`, `cumsum(f, 2)`.
* **Mixed-type methods** belong to the component of the *superior* class in
  MATLAB's dispatch (e.g. `times(::SingFun, ::ChebTech)` lives in singfun,
  `plus(::DeltaFun, ::BndFun)` in deltafun, anything involving a ChebFun in
  chebfun, anything involving a ChebFun2 in chebfun2).  Write both argument
  orders where MATLAB's single method handles both.

## 7. Operators and broadcasting

MATLAB `.*`, `./`, `.\`, `.^` map to Julia `.*`, `./`, `.\`, `.^`; any dotted
expression involving a Chebfun object is evaluated **eagerly**, one MATLAB op
at a time (see `src/compat/broadcast.jl`): `f .* g` calls `times(f, g)`,
`f ./ g` -> `rdivide`, `f .\ g` -> `ldivide`, `f .^ p` -> `power`,
`f .+ g` -> `plus`, `.-f` -> `uminus`, `f .> g` -> `gt`, `sin.(f)` -> `sin(f)`
(or `compose(f, op)` if no method exists).  Implement the MATLAB-named
methods (`times`, `rdivide`, `ldivide`, `power`, `plus`, `minus`, `uminus`,
`gt`, `lt`, `ge`, `le`, `eq`, `ne`, `and`, `or`, `not`) for your types, plus
the undotted Julia operators with MATLAB meaning: `+`, `-`, `*` (MATLAB
`mtimes`), `/` (`mrdivide`), `\` (`mldivide`), `^` (`mpower`), `'`
(`ctranspose` = `adjoint`), `transpose`.

## 8. Tests

* Port **every** MATLAB test file `../chebfun/tests/<dir>/test_<name>.m` of
  your component to `test/<dir>/test_<name>.jl`, check for check, with the
  **same tolerances**.  Structure:

  ```julia
  # Port of tests/chebtech/test_sum.m
  using Chebfun, Test, LinearAlgebra, Random
  @testset "chebtech/sum" begin
      for testclass in (ChebTech1, ChebTech2)
          f = make(testclass, x -> exp(x) - 1)
          @test abs(sum(f)[1] - 0.350402387287603) < 10*vscale(f)[1]*eps()
          ...
      end
  end
  ```
  Use the non-exported internals via `using Chebfun: make, ...` or
  `Chebfun.make`.
* `test/<dir>/runtests.jl` includes all `test_*.jl` in that directory (copy
  the template from `test/chebtech/runtests.jl`).  Run one component with
  `julia --project=. test/<dir>/runtests.jl`; run one file with
  `julia --project=. test/<dir>/test_sum.jl`.
* A test that fails must be investigated: usually it is a porting bug
  (rounding, reductions, value semantics).  Compare intermediate results with
  MATLAB (Section 9).  Only if a test cannot pass for a reason outside your
  component, mark it `@test_broken` with a comment explaining why, and list it
  in your report.
* Run tests as `OPENBLAS_NUM_THREADS=1 julia --project=. test/<dir>/runtests.jl`.
* Tests that only check MATLAB-specific things (GUI, display strings,
  `inputname`, string inputs) may be skipped with a comment.

## 9. Comparing against MATLAB

MATLAB R2025a with the original Chebfun is available:

```sh
module load matlab/R2025a
matlab -batch "addpath('/mnt/home/xgao1/project/chebfun_jl/chebfun'); f = chebfun(@(x) exp(x).*sin(5*x)); fprintf('%d %.17g\n', length(f), sum(f))"
```

(startup takes ~20 s; batch several checks into one call).  Use it to check
lengths, coefficients and intermediate values of your port.  The Julia port
should give the same lengths and agree to rounding level (~1e-15 relative)
with MATLAB.

**MATLAB built-ins vs Chebfun code.**  Chebfun itself (`../chebfun`) is
BSD-licensed: port it line by line.  MATLAB's own toolbox functions (ode45, ode78, ode89,
bvp4c, pchip, gmres, ... under the MATLAB installation) are proprietary
MathWorks code: do NOT copy or transliterate their source.  When Chebfun
calls a MATLAB built-in that Julia lacks, implement it from the published
algorithm (papers, documentation) and match MATLAB's behaviour by comparing
outputs (Section 9).  Do not obtain code or tables by any route that a tool
or permission check has blocked.

* `quad2d` for function handles implements Shampine's TwoD algorithm
  (Applied Mathematics and Computation 202, 2008, pp. 266–274) using the
  public MATLAB interface documentation and R2025a black-box comparisons.

## 10. Julia

Use the juliaup-managed `julia` (1.13) on PATH; never `module load julia`.
Run with `julia --project=/mnt/home/xgao1/project/chebfun_jl/chebfun.jl`.
Core dependencies: LinearAlgebra, SparseArrays, FFTW, SpecialFunctions,
Random, Printf, and Statistics. RecipesBase and PlotUtils are weak
dependencies of the plotting extension. Do not add dependencies without a
strong reason (note it in your report).

## 11. MATLAB comparison harness

`tools/compare/run.jl` runs a list of cases in MATLAB (one batch call) and in
Julia, and compares the results:

```sh
julia --project=tools/compare tools/compare/run.jl tools/compare/cases_core.jl --tol=1e-13
```

Each `cases_*.jl` file defines `CASES = [(name, matlab_code, julia_code), ...]`
where both snippets assign a numeric array/scalar to `out`.  Add a
`tools/compare/cases_<component>.jl` file for your component with
representative cases (lengths, coefficients, values, integrals, roots, ...).
