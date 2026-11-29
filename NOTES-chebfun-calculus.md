# NOTES: @chebfun "calculus" group

Worktree branch `worktree-agent-aec5a4be34156a71f`.  Sources in
`src/chebfun/calculus/` (included from `src/chebfun/include_calculus.jl`), one
compat file `src/compat/extra_chebfun_calculus.jl` (clean-room numeric
`residue` and polynomial helpers), tests in `test/chebfun/test_*.jl` and
`test/misc/test_*.jl`, MATLAB comparison cases in
`tools/compare/cases_calculus.jl`.  The old vertical slice
`src/chebfun/calculus.jl` is now an empty placeholder (everything it provided,
`sum`, `diff`, `cumsum`, lives in `calculus/`).

## 1. What is ported

| file | MATLAB |
|------|--------|
| calculus/roots.jl | @chebfun/roots.m (all options: all, complex, nojump, nozerofun, nobreaks, qz, recursion, ...) |
| calculus/sum.jl | sum.m (whole domain, `[a b]`, chebfun limits, `dim`) |
| calculus/cumsum.jl | cumsum.m (m-fold, fractional -> fracInt, finite dim, deltas, trig with nonzero mean) |
| calculus/diff.jl | diff.m (n-th derivative, delta functions at jumps, finite dim, fractional -> fracDiff) |
| calculus/coeffs.jl | chebcoeffs.m, chebpoly.m (deprecated method), trigcoeffs.m, legcoeffs.m, jaccoeffs.m |
| calculus/norm.jl | norm.m (1, 2, fro, inf, -inf, p; array-valued/quasimatrix matrix norms), normest.m, innerProduct.m |
| calculus/stats.jl | mean.m, std.m, var.m, cov.m, prod.m, cumprod.m, integral.m, quad.m |
| calculus/conv.jl | conv.m (Hale-Townsend + `'old'` quadrature method, `'same'`), circconv.m |
| calculus/fraccalc.jl | fracDiff.m, fracInt.m, arcLength.m, area.m, fred.m, volt.m |
| calculus/polys.jl | poly.m, polyval.m, polyfit.m, polyfitL1.m, range.m, residue.m, find.m, kron.m, diag.m, fzero.m, normal.m |
| calculus/top_polys.jl | top-level chebpoly.m (`chebpoly(n, ...)`), legpoly.m, jacpoly.m, hermpoly.m, lagpoly.m, ultrapoly.m, trigpoly.m |
| calculus/top_lebesgue.jl, top_fov.jl, top_gridsample.jl | lebesgue.m, fov.m, gridsample.m |
| compat/extra_chebfun_calculus.jl | MATLAB built-in `residue` (+ roots/poly/conv/deconv helpers), clean-room |

Static transforms (chebfun.dct/dst/idct/idst/dlt/idlt/ndct/nufft/inufft/nufft2,
already ported as `chebfun_dct` etc. in src/toplevel): verified, nothing
missing; test_dct (32), test_dst (31), test_dlt (5), test_idlt (7) all pass.
There are no MATLAB tests/chebfun tests for the other six (misc has
test_nufft/inufft/nufft2, owned by toplevel).

Exported: roots cumsum diff sum chebcoeffs chebpoly trigcoeffs legcoeffs
jaccoeffs norm normest innerProduct mean std var cov prod cumprod integral quad
conv circconv fracDiff fracInt arcLength area fred volt poly polyval polyfit
polyfitL1 residue find kron diag fzero normal legpoly jacpoly hermpoly lagpoly
ultrapoly trigpoly lebesgue fov gridsample (`range` extends `Base.range`).

Conventions used (DESIGN 6): `norm(f, Inf; nargout=2)` -> `(val, loc)`,
`trigcoeffs(f, N; nargout=2)` -> `(a, b)`, `find(f; nargout=2)` ->
`(x, idx)`, `lebesgue(x; nargout=2)`, `fov(A; nargout=3)`.  `roots` returns a
Vector for a scalar-valued chebfun and a NaN-padded Matrix for array-valued
chebfuns/quasimatrices.  `sum` of an array-valued column chebfun is a 1 x m
Matrix (row), of a row chebfun an m-Vector.

## 2. Test results

### 2a. In this worktree (main with the core group merged, 734e3db, + my group)

No failures and no errors in any file.

| test file | pass | broken |
|---|---|---|
| chebfun/roots | 17 | 2 |
| chebfun/sum | 18 | 18 |
| chebfun/cumsum | 17 | 10 |
| chebfun/diff | 6 | 5 |
| chebfun/chebcoeffs | 3 | 6 |
| chebfun/chebpoly | 2 | 6 |
| chebfun/trigcoeffs | 5 | 0 |
| chebfun/legcoeffs | 1 | 5 |
| chebfun/jaccoeffs | 1 | 2 |
| chebfun/ultracoeffs | 2 | 2 |
| chebfun/norm | 14 | 20 |
| chebfun/innerProduct | 4 | 5 |
| chebfun/mean | 9 | 9 |
| chebfun/var | 0 | 3 |
| chebfun/cov | 3 | 7 |
| chebfun/prod | 0 | 14 |
| chebfun/conv | 0 | 21 |
| chebfun/circconv | 4 | 0 |
| chebfun/fred | 2 | 0 |
| chebfun/volt | 2 | 0 |
| chebfun/arclength | 0 | 6 |
| chebfun/fracCalc | 1 | 6 |
| chebfun/polyval | 1 | 3 |
| chebfun/polyfit | 5 | 9 |
| chebfun/polyfitL1 | 0 | 8 |
| chebfun/range | 1 | 10 |
| chebfun/residue | 1 | 3 |
| chebfun/find | 3 | 5 |
| chebfun/kron | 0 | 1 |
| chebfun/diag | 0 | 3 |
| chebfun/dct | 32 | 0 |
| chebfun/dst | 31 | 0 |
| chebfun/dlt | 5 | 0 |
| chebfun/idlt | 7 | 0 |
| misc/chebpoly | 3 | 3 |
| misc/legpoly | 3 | 23 |
| misc/jacpoly | 0 | 3 |
| misc/ultrapoly | 0 | 5 |
| misc/hermpoly | 0 | 14 |
| misc/lagpoly | 0 | 9 |
| misc/lebesgue | 2 | 9 |
| misc/fov | 3 | 2 |
| misc/ultra2ultra | 4 | 0 |
| misc/lobpts | 8 | 1 |
| misc/radaupts | 8 | 1 |
| misc/pswfpts | 7 | 1 |
| **total** | **235** | **260** |

Every broken check is a `@test_broken` with a comment `# needs <group>:
<what>` directly above it.  After the core merge the comments were refreshed by
running each broken check as a plain `@test` and recording the first missing
method: almost all now wait only for **struct** (`isPeriodicTech`, `issing` --
used by core's restrict/horzcat --, `transpose`/`adjoint`, scalar `vscale`,
`extractColumns`, `cheb2quasi`, `quasimatrix`, `mat2cell`, `cheb2cell`,
`repmat`, `isfinite`, `iszero`, `logical`, `dirac`) and **arith** (`abs`,
`power`, `conj`, `log`, `sqrt`, `sign`, `rdivide`, `minandmax`, `maximum`,
`eq`/`le`/`not`, `heaviside`, `mtimes` with matrices/vectors); a few need
linalg (`chebfun_interp1`, `vander`, `\`), chebfun2 (kron), chebop (diag),
and test_conv additionally needs the core/classicfun fixes of section 4.
Section 2b shows that they pass once those groups are merged.

### 2b. Dev integration (my branch + core + struct + arith + linalg branches)

To validate the broken tests, I assembled a scratch package from my HEAD plus
the committed files of the core, struct, arith and linalg branches (no git
operations on those worktrees; `git archive` of the branches into my
scratchpad) and ran all calculus tests there.

Result (latest run, branches as of 2026-11-29 ~05:00): **all calculus checks
pass** (481 checks in the calculus test files + re-enabled misc checks) except

* test_kron (1 block): needs chebfun2 (not ported yet);
* test_diag (3): need chebop `operatorBlock_mult` (not ported yet);
* test_sum (1) and test_innerProduct (1): fail in the assembly only because the
  arith branch's newest `exp(::ChebFun)` calls `mexp`, which lives in a compat
  file not on that branch; with the previous arith commit both passed.

This used two 2-line patches of other components' bugs (section 4, items 1-2).

## 3. Methods my code calls that belong to other groups

(The core group's requests -- `roots(f, "nozerofun", "nojump", "nobreaks")`,
`chebcoeffs(f, n)`, `trigcoeffs(f, n)`, `norm` incl. on `[0, Inf]`, `normest`
-- are all provided and tested.  I define no `getindex`, call syntax or
`getproperty` for ChebFun.)

* core: chebfun constructor features (splitting, `"exps"`, cell inputs
  incl. Tuples for cells of numbers, `"resampling"`, `"vectorize"`,
  `"chebkind"`, `chebfun(f::ChebFun)`, `chebfun(onefun, dom)`,
  `chebfun(funs)`), `get(f, "vscale"/"lval")`, `feval(f, x, "left"/"right")`,
  `restrict`, `overlap`, `tweakDomain`, `defineInterval`, `simplify`, `merge`,
  `hcat`/`vcat` (horzcat), `getindex` (`F[:, k]`), `domain`.
* struct: `transpose`/`adjoint`, scalar `vscale` (MATLAB semantics), `numColumns`
  (Quasimatrix), `extractColumns`, `mat2cell`, `cheb2cell`, `cheb2quasi`,
  `quasimatrix`, `quasi2cheb`, `repmat`, `issing`, `isfinite`, `iszero`,
  `logical`, `dirac`, `isdelta`/`isPeriodicTech` (see 5).
* arith: `abs`, `sign`, `sqrt`, `exp`, `log`, `conj`, `real`, `imag`, `power`,
  `times`, `rdivide`, `minus`/`plus` with rows, `mtimes` (incl.
  `ChebFun * Matrix/Vector`, row * column), `compose`, `minandmax`,
  `findmax`/`findmin`/`maximum`/`minimum`, `eq`/`le`, `not`, `heaviside`.
* linalg: `svdvals` (norm 2 of array-valued), `\` (jaccoeffs piecewise),
  `chebfun_interp1` (chebfun.interp1, polyfitL1), `vander` (test).
* chebfun2: `chebfun2_outerProduct`, `chebfun2()` (kron).
* chebop: `operatorBlock_mult`, `operatorBlock_outer` (diag, kron with "op").
  Name chosen as `<class>_<method>` with the MATLAB class name; the chebop
  group should define these names (or tell me to rename).
* plotting: `plotData` (area).

## 4. Bugs found in other components (not fixed by me)

1. **core, `defineInterval`** (src/chebfun/core/define.jl,
   `_defineInterval_columnsDefineInterval`): when `subInt` touches an end of
   `f.domain` (e.g. covers all of it), `fLeft`/`fRight = restrict(f, [a, a])`
   is empty and `[pvL[1:end-1, :]; g.pointValues; pvR[2:end, :]]` throws
   `DimensionMismatch` (0x0 vs n x 1).  MATLAB concatenates `[]` happily.
   Reproduce: `conv(chebfun(x -> x, [-1, 1]), chebfun(x -> sin(5x), [2, 4]))`
   (conv's `myplus` calls `defineInterval(h, [c, d], hTmp)` with `[c, d] ==
   domain(h)`).  Expected: domain [1, 3, 5], `norm(conv(f,g) - conv(g,f)) ~ 1e-16`
   (that is what I get with a 2-line patch treating empty pvL/pvR as 1 x m).
   All of test_conv depends on this.
2. **classicfun, `conv(::BndFun, ::BndFun)`** quadrature branch
   (src/classicfun/bndfun.jl, `lp = legpts(ceil(Int, (M + N + 5) / 2), [a, b])`):
   needs `; nargout = 2`, otherwise `lp[1]`, `lp[2]` are numbers and
   `vec(::Float64)` throws.  Reproduce:
   `conv(chebfun(sin), chebfun(cos, [-1, 1] ./ 1e3))`.  With the fix the
   result agrees with the `'old'` method to 4e-18.
3. **core, numeric option flags**: `chebfun(op, dom, "extrapolate", 1)` throws
   `TypeError: non-boolean (Int64) used in boolean context`; MATLAB accepts
   `1`.  (volt.m passes `'extrapolate', 1`; I pass `true` instead.)
4. **chebtech, `vals2coeffs` tail noise / lengths**: `chebfun(x -> tanh(3x))`
   has length 76 (MATLAB 72); at n = 129 the coefficients agree to ~1e-17
   absolute but e.g. c[68] = -2.8801e-15 (MATLAB -2.8718e-15), and
   `standardChop` then gives 76 instead of 72.  Similarly
   `cumsum(chebfun(x -> 1/(1+25x^2)).funs[1])` has length 162 (MATLAB 158;
   `simplify` after the cumsum).  Probably the FFT details (the new `mfft` may
   fix it).  Values agree to rounding level.
5. **infrastructure, `evalop`**: Julia `sin(Inf)`, `cos(Inf)` throw
   `DomainError`, MATLAB returns NaN; constructors on unbounded domains
   evaluate at +-Inf.  My tests guard such ops (`isfinite(x) ? sin(10x) : NaN`,
   with a comment).  Consider catching DomainError -> NaN in `evalop`.
6. **toplevel, `chebpolyval(c, x::ChebFun)`**: not implemented (test_chebpolyval
   pass(2) still skipped there).

## 5. Deviations from MATLAB and other remarks

* `cumsum(f, m, 2)` (finite dimension, array-valued): MATLAB calls the
  2-argument FUN/CUMSUM with 3 arguments and errors ("Too many input
  arguments", checked in R2025a); the port does the m-fold cumulative sum
  across the columns, which is what the code intends.
* `residue` (numeric, MATLAB built-in): clean-room implementation from the
  documented behaviour (DESIGN 9): poles from the companion matrix, direct
  term by long division, poles equal within relative 1e-3 grouped (cluster
  mean), ordered by decreasing magnitude; residues of repeated poles from a
  Taylor-series division.  Outputs agree with MATLAB R2025a to ~1e-15 on the
  test cases (simple, repeated and complex poles, inverse conversion).  (I had
  looked at MATLAB's residue.m before the clean-room rule reached me; the code
  was then rewritten from scratch from the documentation only.)
* `conv(f, g, "old")` uses MATLAB's `integral`; replaced by a private adaptive
  Gauss-Kronrod (7,15) quadrature (`_conv_integral`, 10 initial subintervals,
  AbsTol = RelTol = 1e-15).
* `area` (a plotting function) returns the `(x, y)` data MATLAB passes to the
  built-in AREA (from `plotData`), since Julia has no AREA plot here.
* `find`: `f == 1/2` in MATLAB is `f .== 1/2` (broadcast -> `eq`) in Julia.
* `cumsum`, `trigcoeffs`, `polyfit` inline the one-line bodies of @chebfun
  `isdelta` (`any(isdelta, f.funs)`) and `isPeriodicTech`
  (`isPeriodicTech(f.funs[1])`) so that cumsum works before the struct merge;
  no methods of struct are defined here.
* `innerProduct`: same-breakpoint inputs skip `overlap` (identical to MATLAB,
  where overlap returns immediately in that case); on unbounded domains
  `cheb2quasi` is only called for array-valued inputs (it is the identity for
  a single column), so `norm`/`innerProduct` of scalar chebfuns on `[0, Inf]`
  work before the struct merge (core needs this).
* `prod`/`std` use elementwise `exp.`/`sqrt.` (Julia `exp(matrix)` is the
  matrix exponential).
* MATLAB cells of numbers (`chebfun({-1, 2}, dom)`) must be Tuples in Julia
  (`chebfun((-1, 2), dom)`) with the core constructor (a `Vector{Any}` of
  numbers is numeric data there).
* Tests: MATLAB `norm(M)` on matrices -> `opnorm`; `max(abs(x(:)))` ignoring
  NaN -> `Chebfun.mmaximum`; checks whose setup needs another group are in
  `@test_broken begin ... end` blocks.
* Top-level functions (ported by my helper agent): `chebpoly(n, ...)`
  dispatches on `n::Union{Real,AbstractArray}` (the @chebfun method on
  `AbstractChebfun`); a private sparse `_chebpoly_convertmat` replaces
  `ultraS.convertmat` until @ultraS is ported; `fov` copies a passed pref;
  `trigpoly(1)` = exp(-i pi x) as in MATLAB; legpoly method 3 with "norm"
  ignores the domain scaling as in MATLAB.  MATLAB agreement: chebpoly,
  trigpoly exact; legpoly/jacpoly ~1e-15; ultrapoly ~1e-14 (same error size as
  MATLAB vs 256-bit reference); lebesgue exact except 40 equispaced points
  (ill-conditioned: 564 vs 567 points, 1e-6 values; both MATLAB and Julia are
  ~1e-7 from a 256-bit reference); fov length 212 vs 211 (tail noise).
* Re-enabled misc checks that were skipped for lack of my methods:
  test_ultra2ultra now uses `ultracoeffs` (pass), test_lobpts/test_radaupts
  pass(8) and test_pswfpts pass(1) are `@test_broken` until arith/core merge.

## 6. MATLAB comparison (tools/compare/cases_calculus.jl)

Run with `julia --project=tools/compare tools/compare/run.jl cases_calculus.jl`
against the dev-integration package: 44 of 48 cases agree to < 1e-13 relative
(most to ~1e-16): sum (whole/sub-domain/array/dim 2/unbounded), cumsum (values,
m = 2, coefficients, trig, singfun), intmat, roots (bessel, breaks, array, 'all',
unbounded), norm (2, 1, inf with location, 3), innerProduct, mean, normest,
chebcoeffs kind 2, legcoeffs (smooth and piecewise), jaccoeffs, trigcoeffs (c and
a/b), poly, polyfit, residue, conv (values, B-spline), fracInt, arcLength,
var/std, cov, prod, range, polyval, chebpoly, legpoly, jacpoly, lebesgue.
Differences:

* `cumsum length` (162 vs 158) and `diff coeffs` (75 vs 71 coefficients; the
  input `chebfun(tanh(3x))` already has 76 vs 72): lower-layer chop
  differences, section 4 item 4.  Values agree.
* `diff 3 breaks`: third derivative of sin on [-1 0 1], relative difference
  1.0e-13 (values -0.8775825618902459 vs -0.877582561890155): rounding of the
  third derivative (lengths agree).
* `circconv`: fixed after the run (now returns `chebfun(onefun, dom)` like
  MATLAB; checked by hand: trigtech, length 3, values identical to MATLAB).
