# NOTES: @chebfun group "approx"

Ported (line by line from the MATLAB files) into `src/chebfun/approx/`,
included from `src/chebfun/include_approx.jl`:

| MATLAB | Julia file | exported |
|---|---|---|
| aaa.m (incl. parseInputs, cleanup, cleanup2, aaa_autoZ, local prz, diffbary) | aaa.jl | `aaa` |
| aaatrig.m (incl. cleanuptrig, autoZ) | aaatrig.jl | `aaatrig` |
| ratinterp.m (all node types, robust degree reduction, ratbary) | ratinterp.jl | `ratinterp` |
| trigratinterp.m | trigratinterp.jl | `trigratinterp` |
| @chebfun/chebpade.m (Clenshaw-Lord, Maehly) | chebpade.jl | `chebpade` |
| @chebfun/cf.m (polynomial + rational CF, getBlock, quasimatrices) | cf.jl | `cf` |
| @chebfun/trigpade.m | trigpade.jl | `trigpade` |
| @chebfun/trigremez.m | trigremez.jl | `trigremez` |
| minimax.m (all ~30 subfunctions: kernel, barycentric rational trial function, exchange, findExtrema, rootsdiff, leja, orthspace, pzeros, CF / AAA-Lawson (aaamn_lawson) / CDF initialisations, refGen, pwiselin) | minimax.jl | `minimax` |
| @chebfun/remez.m | remez.jl | `remez` |

New compat helpers (MATLAB built-ins, implemented from documented behaviour
and checked against MATLAB outputs): `src/compat/extra_chebfun_approx.jl`
(included from include_approx.jl): `msvd0` (svd(A,0)), `mnull` (null),
`mconv` (conv), `mpolyder` (polyder), `mrecip` (1./z with MATLAB's
`1/(0+0i) = Inf`), `mstrncmpi`.  FFTs use compat `mfft`/`mifft`.

## Conventions

* Outputs follow DESIGN 6: `nargout::Int=1` keyword.  `nargout <= 1` returns
  what MATLAB's first output is: `aaa`/`aaatrig`/`minimax`/`remez`/`cf`/
  `trigremez` -> the approximant (function for aaa, chebfun p otherwise);
  `chebpade`/`ratinterp`/`trigratinterp`/`trigpade` -> the function handle r
  (MATLAB returns r_handle for one output).  `nargout > 1` returns the full
  MATLAB output tuple (aaa: `(r, pol, res, zer, zj, fj, wj, errvec, wt)`;
  minimax: polynomial `(p, err, status)`, rational `(p, q, rh, err, status)`;
  ratinterp: first `nargout` of `(p, q, r, mu, nu, poles, residues)` because
  poles/residues are only computed for nargout > 5/6, ...).  `status` is an
  MStruct.  Function outputs (r, rh, ...) accept a number or an array.
* aaa `"deriv_deg", k` returns a `Vector` of k+1 functions (MATLAB cell).
* Function inputs are Julia functions evaluated pointwise (or VecOp /
  chebfun); MATLAB string inputs (`'abs(x)'`) are not supported (error).
* `[]` placeholders -> `nothing`.  A MATLAB 1x2 domain argument is a
  length-2 real vector.

## Tests (run against main = core + struct + calculus + linalg merged; arith not yet)

Tests needing methods of groups not yet merged are guarded
(`hasmethod`-based, specific to ChebFun) and recorded as `@test_broken`
with a "needs <group>: <what>" comment; they switch on automatically once
the methods exist.

| test file | now (main + this branch) | with a local arith stand-in (not committed) |
|---|---|---|
| test/chebfun/test_aaa.jl | 42/42 pass | 42/42 |
| test/chebfun/test_aaatrig.jl | 46 pass, 2 broken | same |
| test/chebfun/test_cf.jl | 7 pass, 1 broken (abs) | same |
| test/chebfun/test_chebpade.jl | 1 broken (needs rdivide, minandmax) | 6/6 pass |
| test/chebfun/test_trigpade.jl | 1 pass, 1 broken (rdivide, imag, minandmax) | 30/30 pass |
| test/chebfun/test_trigratinterp.jl | 20 pass, 1 broken (rdivide of trig chebfuns) | 24/24 pass |
| test/chebfun/test_trigremez.jl | 1 pass, 1 broken (minandmax) | 4 pass, 3 broken (abs, mixed-tech minus) |
| test/misc/test_ratinterp.jl | 12 pass, 13 broken | 27 pass, 2 broken (abs) |
| test/misc/test_minimax.jl | 1 broken (minandmax for norm Inf) | 8 pass, 5 broken (abs, sqrt) |

There is no tests/chebfun/test_remez.m; test/chebfun/test_remez.jl (new,
4/4 pass) checks that remez forwards to minimax.

Broken for reasons outside the group:
* aaatrig (both forms): `r(Inf)` -- toplevel `revaltrig` evaluates
  `cot`/`csc` at `Inf`, which throws a DomainError in Julia (MATLAB: NaN).
  Fix belongs to toplevel revaltrig (use NaN-returning cot/csc).
* everything else: arith (rdivide/ldivide incl. trig and mixed
  chebtech/trigtech chebfuns, power, abs with breakpoints, sqrt, real, imag,
  conj, minandmax/findmax used by calculus `norm(f, Inf)`), calculus
  `residue(p, q)` (ratinterp test 1).

MATLAB comparisons: `tools/compare/cases_approx.jl` (19 cases) on current
main: 18 agree with MATLAB R2025a (relative differences 0 to 2e-15, except
poles of tan far outside the sample set, 8e-9); the trigpade case needs
arith's `rdivide`.  Ad-hoc scripts (and a local arith stand-in) also matched
lengths, degrees, support points, pole/zero counts and values for aaa,
aaatrig, ratinterp (all node types), trigratinterp, cf (even/odd/rational
paths), chebpade, trigpade, trigremez (polynomial and rational) and minimax
(polynomial and rational; CF and AAA-Lawson initialisations; poles and zeros
in `status`).

Known MATLAB-vs-Julia differences (rounding-sensitive problems, not bugs):
* AAA on the piecewise constant "troublesome poles" test (sign function on
  [-3,-1]U[1,3]): the Loewner matrices are degenerate in the first steps and
  the support point sequences diverge after step 6 (both pass the test).
* AAA-Lawson with `"sign", 1` and 100 damped steps (test 30): final error
  0.0056 vs MATLAB 0.0054 (the 'sign' weight vector V*(1./s.^2) and many
  damped iterations amplify rounding; checked that the first-step SVD and
  weights agree with MATLAB, including singular vector signs).
* AAA/AAAtrig resolved to machine precision: the support points chosen
  after the error reaches ~1e-13 are noise-driven.

## Fix made during integration

* Complex AAA: OpenBLAS `zgemv` turns `(Inf + 0i) * w` into `NaN + NaN*i`
  (MKL/MATLAB keep it infinite), so `isinf(D)` did not detect the support
  points; all AAA errors were NaN, AAA ran to mmax = 100 and cleanup reported
  ~90 Froissart doublets (reported by linalg via `conformal`).  Rows of the
  Cauchy matrix with infinite entries are now summed with textbook complex
  arithmetic (`_aaa_matvec`); conformal's aaa calls now give MATLAB's pole
  counts and no doublets.

## Methods used from other groups (call signatures as in MATLAB)

core: `chebfun(op, dom, n)`, `chebfun(vals, dom)`, `chebfun(c, dom,
"coeffs")`, `chebfun(c, "coeffs", "trig")`, `chebfun(op, dom, "trig")`,
`chebfun(op, dom, "splitting", "on")`, `chebfun(op, dom, "eps", tol,
"splitting", "on")`, `chebfun(vals, dom, "tech", ChebTech1/2)`, `feval`,
`newDomain`, `defineInterval(ChebFun(), dom, g)`, `simplify`, `domain`.
struct: `numColumns`, `length`, `isreal`, `issing`, `isdelta`,
`isPeriodicTech`, `vscale`, `cheb2quasi`, `transpose` (ChebFun and
Quasimatrix).  calculus: `chebcoeffs(f, n)`, `trigcoeffs(f)`, `norm(f)`,
`norm(f, Inf)`, `roots(f)`, `roots(f, "all")`, `roots(f, "nobreaks")`,
`diff(f)`, `residue(p, q)` (destructured as `residues, poles = residue(p, q)`,
i.e. a tuple `(r, p, k)` is expected).  arith: `plus/minus/times/rdivide`
(also trig and mixed-tech operands, different breakpoints), `power`,
`real/imag/conj`, `abs`, `sqrt`, `cos/exp` etc. (tests only).
toplevel: `reval`, `revaltrig`, `prztrig`, `_meigvals` (MATLAB eig(A,B)),
`_polyroots` (MATLAB roots), `bary`, `baryWeights`, `trigBary`,
`trigBaryWeights`, `chebpts`, `trigpts`, `coeffs2vals/vals2coeffs`.

## Deviations from MATLAB (and why)

* `eigs` (cf.m for Hankel matrices larger than 1024) -> full symmetric
  `eigen`; in getBlock the eigenvalue list is truncated to the
  `min(n+10, length(c))` largest magnitudes, as eigs would return.
* Plotting options (`minimax ... "plot"/"plotfcns"`, `trigremez "plotfcns"`,
  aaamn_lawson `"plot"`) are accepted and ignored (plotting component).
* minimax's `try ... catch` around the CF initialisation (and cfInit's) does
  not swallow Julia programming errors (`MethodError`, `UndefVarError`);
  MATLAB errors (ChebfunError, LAPACK, bounds) are caught as in MATLAB.
* minimax: if the first trial-function branch finds several sign-consistent
  eigenvectors, MATLAB continues with a matrix-valued levelled error and
  fails later with an array-size error; the port throws a ChebfunError at
  that point (same control flow: caught by the CF try, otherwise
  propagated).
* trigratinterp: if the degree reduction would make n negative with m
  unchanged, MATLAB loops forever; the port breaks out (fixed point).
* trigremez: the levelled error of the rational trial function is
  `real(h)` (MATLAB keeps a complex eigenvalue with |imag| < 1e-13).
* minimax/aaamn_lawson closures capture values explicitly (`let`), since
  Julia closures capture bindings while MATLAB anonymous functions capture
  values.
* String inputs (`aaa('abs(x)', Z)`, `minimax('exp(x)', 5)`) are not
  supported; the corresponding test checks are replaced by function-input
  checks (commented).
* test_trigratinterp uses MATLAB's `seedRNG(6178); rand` draws (hard-coded),
  because rational interpolation in random points near the poles of tan is
  sensitive to the draw (with Julia's draws, both MATLAB and Julia exceed
  the tolerances).  test_ratinterp's deprecated `domain(-1,1)` input is
  replaced by a comparison of an explicit and the default domain.

## Infrastructure notes for the integrator

* `x .^ 4` (integer literal) with a ChebFun hit `Base.literal_pow` with
  `RefValue`-wrapped arguments in compat/broadcast.jl at the time of writing
  (tests use `x .^ 4.0`); may be fixed on main now.
* calculus must make `norm(f::ChebFun, Inf)` win over
  `LinearAlgebra.norm(itr, p::Real)` (it does on main).
