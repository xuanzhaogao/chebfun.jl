# NOTES: chebfun group "arith"

Pointwise arithmetic and elementary functions of @chebfun (DESIGN.md 1b).

## Ported (src/chebfun/arith/, included from src/chebfun/include_arith.jl)

All 104 MATLAB files of the group:

| Julia file | MATLAB files |
|---|---|
| common.jl | (private helpers `_arith_*`: numel/F(k)/quasimatrix building, pref copies, `_arith_fevalmat`) |
| plus.jl | plus, minus, uminus, uplus (+ Julia `+`, `-`) |
| times.jl | times, mtimes (+ Julia `*`) |
| rdivide.jl | rdivide, ldivide |
| power.jl | power, mpower, sqrt, realpow, realsqrt, pow2 (+ Julia `^`) |
| compose.jl | compose (unary, binary, chebfun∘chebfun with breakpoints of g, splitting branch) |
| elementary.jl | sin cos tan sec csc cot sinh cosh tanh sech csch coth asin acos atan asec acsc acot asinh acosh atanh asech acsch acoth sind cosd tand secd cscd cotd asind acosd atand asecd acscd acotd exp expm1 erf erfc erfcx erfinv erfcinv gamma sinc log log10 log2 log1p reallog |
| abs.jl | abs, sign, heaviside |
| rounding.jl | floor, ceil, fix, round, mod, rem |
| complex.jl | real, imag, conj, complex, angle, hypot, atan2 (+ `atan(y, x)`), atan2d, unwrap |
| bessel.jl | besselj, bessely, besseli, besselk, besselh, airy |
| ellip.jl | ellipj, ellipke |
| max.jl | minandmax, max, min, cummax, cummin |
| logical.jl | and, or, not, xor, eq, ne, lt, le, gt, ge, any, all (+ `&`, `|`, `!`) |
| misc.jl | nchoosek, nextpow2 |

src/compat/extra_chebfun_arith.jl: MATLAB-semantics scalar helpers `mgamma`
(Inf at the poles), `merfinv`/`merfcinv` (NaN outside the domain),
`mbesselj/y/i/k/h` (complex for negative x, Inf at the singularity),
`mairy(K, x)`, `mreallog`, and ports of MATLAB's own `ellipj`/`ellipke` AGM
algorithms (`mellipj`, `mellipke`, vectorised exactly as MATLAB so that the
iteration count is shared by all entries).

The slice file src/chebfun/arith.jl is now only a comment.

### Julia API decisions
* Operators: `+ - *` (mtimes) `^` (mpower) for chebfuns/numbers; dotted
  operators go through ChebStyle broadcasting (`.*` times, `./` rdivide,
  `.\` ldivide, `.^` power, `.== .!= .< .<= .> .>=` eq/ne/lt/le/gt/ge);
  `&`, `|`, `!` = and/or/not for ChebFun.  Undotted comparisons are *not*
  defined (Julia `==` must stay Boolean).  `/` (mrdivide) is **not** defined
  here: it belongs to linalg (their mldivide.jl defines `/`); the old slice's
  `/(f::ChebFun, c::Number)` was removed to avoid a duplicate.
* A numeric vector operand of plus/times/rdivide is a MATLAB row (one entry
  per column); in mtimes a Vector is a MATLAB column (`f * [1, 2]` needs 2
  columns in f).
* max/min (DESIGN 2/6): `maximum(f)`/`max(f)` = MATLAB `max(f)`;
  `findmax(f)` = `[y, x] = max(f)`; `max(f, "local")` (y) and
  `findmax(f, "local")` ((y, x)); `max(f, g)` pointwise (g chebfun or
  scalar); `max(f, nothing, dim)`.  `max(f[, flag]; nargout=2)` also works.
  `minandmax(f[, "local"])` always returns `(y, x)`.  Shapes: scalar-valued
  chebfun -> numbers (max/min), length-2 vectors (minandmax), vectors
  (local); array-valued/quasimatrix -> 1 x m / 2 x m / n x m matrices.
* `ellipj(u, m[, tol_or_pref]; nargout=1..3)`, `ellipke(m[, tol_or_pref]; nargout=1..2)`
  (cost depends on nargout, DESIGN 6).
* `sinc(f)` is Chebfun's sin(x)/x (unnormalised), defined as a method of
  `Base.sinc`.
* `airy` extends `SpecialFunctions.airy` (SpecialFunctions exports a
  deprecated `airy(k, x)`; a separate `Chebfun.airy` would clash for
  `using Chebfun, SpecialFunctions`).  This needs `import SpecialFunctions:
  airy`, done in include_arith.jl -- integrator: consider adding `airy` to
  the SpecialFunctions import list in src/Chebfun.jl.
* Exports (include_arith.jl): compose plus minus uminus uplus times mtimes
  rdivide ldivide power mpower realpow realsqrt reallog pow2 nextpow2 fix
  heaviside atan2 atan2d unwrap airy ellipj ellipke nchoosek minandmax cummax
  cummin and or not eq ne lt le gt ge.
* Ops passed to compose: elementary functions compose with the MATLAB-exact
  helpers (DESIGN pitfalls 26-28): exp->mexp, expm1->mexpm1, tan->mtan,
  sinh/cosh/tanh->msinh/mcosh/mtanh, atan->matan, asinh->masinh,
  asin/acos/atanh/acosh->masin/macos/matanh/macosh (MATLAB branch sides),
  log/log1p->mlog/mlog1p, log2/log10->mlog2/mlog10, cot/sech/csch/coth =
  1/mtan etc. (as MATLAB's cot.m ...), acot = matan(1/x), acsch =
  masinh(1/x), degree inverses (180/pi)*m*(x), power via mpower (libm pow).
  sin/cos/sind/... use Julia's.

## Tests (test/chebfun/test_*.jl, 49 files)

Ported (with a helper agent) from tests/chebfun: abs atan2 tan exp log
realpow realsqrt sqrt power nextpow2 plus minus times mtimes rdivide sign
floor fix round real imag complex hypot besselh besselj airy ellipj ellipke
max min minandmax cummax cummin and or not eq ne lt le any all unwrap
besselyk compose_binary compose_chebfuns compose_unary erfX splitting_abs
trig.  test/chebfun/runtests.jl is the template copy.

The groups struct, calculus and linalg are not merged yet, so the tests
cannot run in this worktree alone.  I ran them in a scratch integration tree
(this branch merged with main incl. core, plus the current uncommitted files
of the struct, calculus and linalg worktrees):

Last full run (integration tree = this branch + main with core + the then
current struct/calculus files): **678 pass, 3 fail, 0 errors** over the 49
files; the 3 failures were then fixed and the three files re-run (power, plus,
rdivide: 103/103 pass):
* power pass(31), plus pass(28): random-point dependent checks (see below);
  now use MATLAB's seedRNG(6178) points.
* rdivide pass(24): MATLAB's check is overwritten in MATLAB (and false there).
Core's tests that exercise arith (nodots, trigcasting, changeTech, truncate):
45/45 pass in the same tree.  A run against current main (core + struct +
calculus + linalg merged) was started but had not finished when this report
was written.

Test changes w.r.t. MATLAB (all commented in the files):
* MATLAB cells of constants `{-1, 1}` are tuples `(-1, 1)` (core's
  constructor treats `Any[-1, 1]` as numeric data).
* MATLAB `.^` in constructor ops is `mpower` where the last bit matters.
* power pass(19-21): the MATLAB helper `normest(f, dom)` samples
  `sum(dom)*rand - dom(1)`, i.e. partly outside dom (huge extrapolation);
  MATLAB's seedRNG(6178) points happen to lie inside dom.  The Julia helper
  samples dom.
* power pass(31), plus pass(28): tolerance relative to the largest value at
  random points near a singularity; MATLAB gives exactly the same errors as
  Julia at the same points (checked), but its random points come closer to
  the singularity (larger tolerance).  A deterministic point near the
  singularity is added.
* plus/minus pass(15) (uint8) skipped; plus/minus pass(16) (always true in
  MATLAB) is `@test_throws`; max/min/minandmax pass(7) `numel(y == 3)` ->
  `length(y) == 3`; checks needing chebfun2/chebfun2v/chebfun3/chebfun3v
  (mtimes column*row, compose_chebfuns pass(16-30)) are guarded by
  `isdefined(Chebfun, :chebfun2)` etc.

## Methods needed from other groups (called with MATLAB signatures)

* core (now on main): overlap, thresholdBreakpointValues, domainCheck,
  addBreaksAtRoots(f[, tol/pref]), addBreaks(f, r), getRootsForBreaks,
  merge(f[, pref/index]), simplify(f[, pref]), restrict, chebfun_tolUnique,
  `chebfun(f, dom, "tech", T)`, `chebfun(funs::Vector{Fun})`, feval with
  "left"/"right".
* struct: dimCheck, cheb2cell, mat2cell(f) (vector of column chebfuns),
  num2cell, quasi2cheb, quasimatrix(f), numColumns/size/isempty/isreal/vscale
  for Quasimatrix, isPeriodicTech(::ChebFun), isfinite, issing, isdelta,
  transpose, adjoint.
* calculus: roots(f, "nojump", "nozerofun", ...), diff(f, n) (incl. array
  valued / quasimatrix), normest, innerProduct (mtimes row*column).
* linalg: `/` (mrdivide).
* chebfun2: `chebfun2_outerProduct` (mtimes column*row).  MATLAB compose also
  has CHEBFUN2/CHEBFUN2V/CHEBFUN3/CHEBFUN3V ops (`compose(f, F2)`, `F2(f)`):
  per DESIGN 6b these mixed-type methods belong to chebfun2/chebfun3
  (`compose(f::ChebFun, op::ChebFun2)` etc.); not ported here.

## Lower-layer observations (not fixed here)

* Lengths: many chebfuns differ in length from MATLAB by a few coefficients
  (e.g. `chebfun(x -> sin(3x))`: 24 vs MATLAB 20; `exp(x)` on [1,10]: 24 vs
  23).  The cause is noise-level differences of the coefficients from
  `vals2coeffs` (FFT): `standardChop` applied to MATLAB's 33 coefficients
  gives MATLAB's 20; applied to Julia's (which differ by ~1e-17) gives 24.
  The new src/compat/fft.jl (mfft/mifft, MATLAB-exact) should fix this once
  chebtech uses it.  Values agree to rounding level.
* The chebtech `times` of two real chebtechs returned complex coefficients
  (non-exact conjugate symmetry of the complex FFT); fixed on main.
* trigtech compose: with circle = chebfun(x -> exp(pi*im*x), "trig"),
  `compose((1.2*circle).funs[1].onefun, tanh)` has length 275 vs MATLAB 271
  (the direct constructor gives 271 in both).  This is why
  `length(abs(diff(C)))` for test_conformal's C = tanh(1.2*circle)/2 differs
  (abs itself adds the same 2 coefficients as MATLAB: C 275 -> 277 vs MATLAB
  271 -> 273; for the other two curves of test_conformal abs(diff(C)) has
  MATLAB's lengths 57 and 601).

## Deviations from MATLAB

* ne: MATLAB sets `h.pointValues = double(logical(pv(~isnan(pv))))`, which
  drops NaN entries (a shorter vector); here NaN entries become 0 (one value
  per breakpoint).
* composeTwoChebfuns: `max(vscale(f), vscale(g))` (elementwise in MATLAB,
  which errors in `||` for array-valued f) uses the largest entry.
* unwrap: MATLAB's `mymod` stacks the four columns and returns one minimum,
  so `idx1` is a scalar (effectively always true); ported literally.
* rdivide of a scalar chebfun by an array-valued one loops over the columns
  (MATLAB indexes `g(k)`, which only works for quasimatrices).
* `compose(f, op, g)` treats an empty chebfun g as "no g" (unary).
* ellipj's `fudge` sets m slightly above 1 to 0, as MATLAB's chebfun/ellipj.m
  does (looks like a MATLAB bug; kept).

## Length parity of compose (follow-up: exp(x) on [-pi, pi])

`x = chebfun("x", [-pi, pi]); length(exp(x))` was 21 in Julia vs 32 in
MATLAB.  Traced step by step against MATLAB: the compose path (chebfun ->
bndfun -> chebtech compose, refinement 'nested', happinessCheck/standardCheck
with tol = chebfuneps*max(hscale, vscale/vscaleF)) is the same; MATLAB is
happy at n = 33 with cutoff 32, Julia at n = 33 with cutoff 21.  The only
difference is the sampled values: the 33 values of x obtained by
`coeffs2vals(prolong(x, 33))` (an FFT) differ from MATLAB's in 14 entries
(<= 4.4e-16); `mexp` of MATLAB's values is bit-identical to MATLAB's exp, and
`standardChop` of MATLAB's coefficients gives MATLAB's 32.  With
`Chebfun.use_fftw_library(".../matlab-R2025a/bin/glnxa64/libmwfftw3.so.3")`
(MATLAB's FFTW), Julia gives exactly MATLAB's lengths: exp(x) 32,
chebfun(sin(3x)) 20, and for exp, expm1, sinh, cosh, tanh, sin, cos, atan,
log(x+11), sqrt(x+11), power(x+11, 0.5), x.^3, abs(x-0.3), exp(sin(x)),
asinh, erf on [-1,1], [-pi,pi], [0,10], [-3,2] (with and without splitting)
all 128 lengths equal MATLAB's (after the erf fix below).  So the remaining
length differences are the FFTW build (src/compat/fft.jl), not arith.

Fixes made while tracing: `erf(f)` now composes with `merf` (openlibm erf,
bit-identical to MATLAB's for real x; SpecialFunctions.erf differs for ~8% of
arguments; this was the one mismatch of the table: erf on [-pi,pi] 56 vs 46),
and `hypot(f, g)` with `mhypot` (openlibm hypot = MATLAB's; Julia's differs
for ~13%).  MATLAB's erfc and atan2 equal Julia's; MATLAB's gamma, erfinv,
erfcinv and erfcx match neither Julia nor openlibm (kept SpecialFunctions').

## MATLAB comparison

tools/compare/cases_arith.jl (74 cases: lengths, breakpoints, pointValues
and values of all families).  In the integration tree: 62/74 cases agree to 1e-13 (with the harness
fix below).  The 12 others differ only in lengths by a few coefficients (or
in the values that depend on them): power3, acos, log neg, floor, fix,
hypot, bessely, besselk, besselh, airy, ellipj, minandmax arr (a tie between
two equal maxima).  The inputs themselves already differ in length (FFTW
build differences, see src/compat/fft.jl), e.g. chebfun(sin(3x)) 24 vs 20.

**Harness bug (tools/compare/run.jl, integrator):** the MATLAB side stores
`real(out(:)')` / `imag(out(:)')`; `'` conjugates, so every complex case
compares against the conjugate.  Use `out(:).'`.
