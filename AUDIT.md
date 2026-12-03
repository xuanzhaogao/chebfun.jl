# MATLAB Chebfun port audit

MATLAB reference `7574c7768`. Julia baseline `aa8e5f9`. This inventory covers 2,015 root/class/private source files and 1,048 test files.

The source index uses `git grep` and Julia method signatures, including generated methods, static helpers, inherited methods, and Julia operator spellings. Entries identify the callable counterpart or the Julia construct that covers the MATLAB file. Qualified root functions require `Chebfun.`. A file match alone does not establish algorithm, option, or accuracy parity.

Test counts are source sites. The MATLAB columns count indexed `pass(...)` assignments and unindexed `pass =` assignments separately. Unindexed assignments may initialize or aggregate a result vector. The Julia columns count `@test`, `@test_broken`, and `@test_throws` or other assertion macros separately. Loops, grouped assertions, version guards, and additional Julia assertions can change the counts. Equal counts establish count coverage only. The coverage column records reconciled checks, including grouped predicates, fallback assignments and overwritten results.

## Numerical ports and remaining gaps

- `chebpolyval` now handles a scalar-valued ChebFun with the upstream two-step Clenshaw recurrence, including multiple coefficient columns, empty coefficients and transposed input. R2025a and Julia both returned length 3 and values `-0.5 - 1im` and `4.5` in a comparison with complex coefficients and a transposed input.
- `uplus(::ValsDiscretization)` and unary `+` return the original discretization. The upstream addition, multiplication and negation files are nine lines each and recurse until R2025a raises `MATLAB:lang:StackOverflow`. They have no numerical result to port.
- The missing `test_pswf` and `test_cheboppref` files are ported. R2025a passed all 8 PSWF checks and all 10 preference checks. The skipped ChebFun-input check in `test_chebpolyval` is restored.
- The MATLAB test runners `chebtest` (436 lines) and `dfstest` (269 lines) have Julia suite equivalents. Their MATLAB-specific runner options and reporting remain outside the numerical port. `dfsroot` (6 lines) is a test-runner path helper covered by the package root lookup.
- The `ode78` and `ode89` wrappers need clean-room Verner 8(7) and 9(8) ODE solvers with continuous extensions. The implementation estimate is several hundred lines per solver, including integration with the ODE solution representation.
- Function-handle `quad2d` requires an independent adaptive cubature implementation, estimated at several hundred lines including error estimation and subdivision. The two guide checks remain broken.
- ChebOp callback properties expand ChebMatrix arguments using the same evaluator as `feval`. Saved properties retain ordinary calls such as `op(3)`, and a property-only `subsref` query returns the stored callback. Explicit domain indexing accepts MATLAB colons and treats the domain as a row for two-dimensional subscripts.
- `aaa`, `aaatrig`, and `minimax` share `chebfun_str2op` for expression strings, including elementary and special functions and scalar constants. The AAA routines sample constants on the supplied or automatically selected nodes. `minimax` returns an exact constant approximant for either output form.
- Review round four detects constant minimax inputs from the constructed ChebFun and preserves AAAtrig's two-support representation for numeric samples. The shared evaluator preserves the complex branch of scaled Ai and Ai′, expands scalar Bessel arguments over order arrays, and uses compensated scalar remainders and componentwise decimal rounding. Binary `pow2(f,e)` follows the integrator's elementwise formula `f .* 2.^e`.

## Broken checks

The baseline contained 48 `@test_broken` sites. The recheck removed 39 obsolete dependency guards across 13 files. The unguarded testsets ran 226 assertions successfully. The review restored the unbounded `-Inf` norm check using `msqrt` and the C1 edge check using `mexp`. Seven sites remain.

### Missing MATLAB built-ins

- [test/chebfun/test_ivp.jl:26](test/chebfun/test_ivp.jl#L26) and [line 31](test/chebfun/test_ivp.jl#L31). Van der Pol comparisons need the `ode78` and `ode89` solvers.
- [test/chebfun/test_ivp.jl:51](test/chebfun/test_ivp.jl#L51) and [line 52](test/chebfun/test_ivp.jl#L52). Complex endpoint comparisons need the same two solvers.
- [test/chebfun2/test_guide.jl:36](test/chebfun2/test_guide.jl#L36) and [line 38](test/chebfun2/test_guide.jl#L38). Checks 9 and 11 need function-handle `quad2d`.

### Floating-point parity

- [test/chebfun/test_compose_chebfuns.jl:235](test/chebfun/test_compose_chebfuns.jl#L235). Chebfun3 fiber QR differs between MATLAB MKL and Julia OpenBLAS. Replaying MATLAB MKL QR passes.

### Removed dependency guards

Line numbers in this subsection refer to the baseline.

- [test/chebfun/test_cf.jl:32](test/chebfun/test_cf.jl) — needs calculus: chebcoeffs(::ChebFun, n) and struct: issing
- [test/chebfun/test_cf.jl:42](test/chebfun/test_cf.jl) — needs core: newDomain, defineInterval
- [test/chebfun/test_cf.jl:50](test/chebfun/test_cf.jl) — needs arith: abs, rdivide and calculus: norm
- [test/chebfun/test_cf.jl:65](test/chebfun/test_cf.jl) — needs core: newDomain, defineInterval
- [test/chebfun/test_cf.jl:81](test/chebfun/test_cf.jl) — needs struct: cheb2quasi, numel/transpose of quasimatrices
- [test/chebfun/test_chebpade.jl:19](test/chebfun/test_chebpade.jl) — needs calculus: chebcoeffs, norm and arith: rdivide and struct: issing
- [test/chebfun/test_trigpade.jl:55](test/chebfun/test_trigpade.jl) — needs calculus: trigcoeffs, norm and core: simplify and arith: rdivide, imag
- [test/chebfun/test_trigratinterp.jl:197](test/chebfun/test_trigratinterp.jl) — needs core: newDomain(::ChebFun, dom)
- [test/chebfun/test_trigratinterp.jl:210](test/chebfun/test_trigratinterp.jl) — needs arith: rdivide(::ChebFun, ::ChebFun) (trig)
- [test/chebfun/test_trigremez.jl:28](test/chebfun/test_trigremez.jl) — needs calculus: norm, roots and core: newDomain and struct: issing, isdelta
- [test/chebfun/test_trigremez.jl:52](test/chebfun/test_trigremez.jl) — needs arith: minus of chebtech and trigtech chebfuns
- [test/chebfun/test_trigremez.jl:69](test/chebfun/test_trigremez.jl) — needs core: splitting and arith: mixed-tech minus
- [test/chebfun/test_trigremez.jl:98](test/chebfun/test_trigremez.jl) — needs arith: abs (breakpoints), rdivide
- [test/chebfun2v/test_compose.jl:52](test/chebfun2v/test_compose.jl) — needs chebfun3: chebfun3, chebfun3v (checks 4-6)
- [test/chebfun2v/test_compose.jl:78](test/chebfun2v/test_compose.jl) — needs chebfun3: chebfun3, chebfun3v (checks 9-10)
- [test/chebfun2v/test_subsref.jl:46](test/chebfun2v/test_subsref.jl) — needs chebfun3: chebfun3, chebfun3v (check 5)
- [test/chebfun2v/test_subsref.jl:78](test/chebfun2v/test_subsref.jl) — needs chebfun3: chebfun3v (checks 8-9)
- [test/chebfun2v/test_subsref.jl:113](test/chebfun2v/test_subsref.jl) — needs chebfun3: chebfun3, chebfun3v (checks 12-13)
- [test/chebfun2v/test_subsref.jl:162](test/chebfun2v/test_subsref.jl) — needs diskfun: diskfun, diskfunv (checks 18-19)
- [test/misc/test_minimax.jl:21](test/misc/test_minimax.jl) — needs calculus: chebcoeffs, norm, roots and core: simplify, splitting
- [test/misc/test_minimax.jl:37](test/misc/test_minimax.jl) — needs arith: abs
- [test/misc/test_minimax.jl:65](test/misc/test_minimax.jl) — needs arith: power, rdivide, abs
- [test/misc/test_minimax.jl:96](test/misc/test_minimax.jl) — needs arith: abs, power, rdivide
- [test/misc/test_minimax.jl:130](test/misc/test_minimax.jl) — needs arith: abs
- [test/misc/test_minimax.jl:162](test/misc/test_minimax.jl) — needs arith: abs, sqrt (singfun)
- [test/misc/test_ratinterp.jl:33](test/misc/test_ratinterp.jl) — needs calculus: residue(::ChebFun, ::ChebFun)
- [test/misc/test_ratinterp.jl:42](test/misc/test_ratinterp.jl) — needs calculus: roots(::ChebFun, "all")
- [test/misc/test_ratinterp.jl:57](test/misc/test_ratinterp.jl) — needs calculus: roots(::ChebFun, "all")
- [test/misc/test_ratinterp.jl:61](test/misc/test_ratinterp.jl) — needs arith: power, rdivide of chebfuns
- [test/misc/test_ratinterp.jl:72](test/misc/test_ratinterp.jl) — needs calculus: roots(::ChebFun, "all")
- [test/misc/test_ratinterp.jl:82](test/misc/test_ratinterp.jl) — needs calculus: roots(::ChebFun, "all")
- [test/misc/test_ratinterp.jl:92](test/misc/test_ratinterp.jl) — needs calculus: roots(::ChebFun)
- [test/misc/test_ratinterp.jl:110](test/misc/test_ratinterp.jl) — needs arith: abs (with breakpoints), rdivide and calculus: norm
- [test/misc/test_ratinterp.jl:131](test/misc/test_ratinterp.jl) — needs calculus: roots(::ChebFun, "all")
- [test/misc/test_ratinterp.jl:142](test/misc/test_ratinterp.jl) — needs calculus: norm(::ChebFun)
- [test/spherefun/test_HelmholtzSolver.jl:8](test/spherefun/test_HelmholtzSolver.jl) — needs linop: trigspec_diffmat, trigspec_multmat
- [test/spherefun/test_Poisson.jl:8](test/spherefun/test_Poisson.jl) — needs linop: trigspec_diffmat, trigspec_multmat
- [test/spherefun/test_gaussfilt.jl:8](test/spherefun/test_gaussfilt.jl) — needs linop: trigspec_diffmat, trigspec_multmat
- [test/trigtech/test_diffmat.jl:13](test/trigtech/test_diffmat.jl) — Needs TrigColloc.

## Verification

All 1,048 test files have Julia counterparts. The coverage column reconciles the 33 flagged files by upstream check, including the restored TrigTech QR check and the full complex pole and Domain comparisons in `ratinterp`.

The first two rounds used Julia 1.13 with `OPENBLAS_NUM_THREADS=1`. Those runs excluded dedicated plotting checks and ran mixed numerical and graphics files intact. The runner used `-O0` with Chebfun inference disabled. ChebFun2, ChebFun3, and SphereFun used `-O1` with Chebfun inference limited to one candidate method.

In the first review round, Julia passed all 98 regression assertions with bundled FFTW. The FFTW 3.3.8 run passed all 58 norm, subscript, and TrigTech QR assertions. MATLAB R2025a confirmed the ChebOp evaluations and unbounded norm, and passed the upstream `ratinterp` (23/23), `detectEdge` (7/7), TrigTech QR (20/20), and ChebFun `rdivide` (26/26) tests. The separately evaluated TrigTech rank-deficient orthogonality error was `9.71e-16` against the original `2.22e-15` tolerance.

In the second review round, Julia passed all 124 assertions in the ChebOp subscript, AAA, AAAtrig, and minimax test files. MATLAB R2025a confirmed standalone ChebOp callbacks, explicit operator evaluation and ChebMatrix expansion, and passed the upstream AAA (42/42), AAAtrig (46/46), and minimax (20/20) tests.

In the third review round, Julia passed all 199 focused assertions, including [52 expression evaluator assertions](test/chebfun/test_str2op.jl), and all 48 supplemental constant-string assertions. R2025a confirmed the seven direct and saved ChebOp calls, the nonconstant expression values, and all 108 upstream approximation checks. R2025a accepts the scalar string in AAA with supplied nodes. In AAAtrig and minimax it raises an indexing error for the scalar strings, so the Julia constant regressions use their exact mathematical values and the equivalent MATLAB function inputs where those succeed.

In the fourth review round, Julia passed all 161 focused approximation and evaluator assertions and matched R2025a in 133 scalar remainder comparisons. R2025a passed all 108 upstream approximation checks and confirmed the negative-argument scaled Ai values, the Bessel row, and the two-support AAAtrig output. The optional degree-zero AAA fit to the zero string raises an SVD error in both implementations.

The third-round results cover the 12 required suites followed by seven supplemental suites. These runs skipped dedicated graphics tests and the graphics block in the mixed quantumstates file. Julia 1.13.0 used bundled FFTW, one BLAS thread and `-O0`. The runner disabled Chebfun inference for ChebFun, ChebTech and TrigTech and limited inference to one candidate method for the other suites.

| Suite | Pass | Fail | Error | Broken |
| --- | ---: | ---: | ---: | ---: |
| `chebfun` | 2244 | 0 | 0 | 5 |
| `misc` | 660 | 0 | 0 | 0 |
| `chebtech` | 832 | 0 | 0 | 0 |
| `trigtech` | 425 | 0 | 0 | 0 |
| `singfun` | 169 | 0 | 0 | 0 |
| `deltafun` | 120 | 0 | 0 | 0 |
| `classicfun` | 140 | 0 | 0 | 0 |
| `linop` | 103 | 0 | 0 | 0 |
| `chebop` | 659 | 0 | 0 | 0 |
| `chebfun2` | 583 | 0 | 0 | 2 |
| `chebfun3` | 810 | 0 | 0 | 0 |
| `chebop2` | 250 | 0 | 0 | 0 |
| `chebmatrix` | 73 | 0 | 0 | 0 |
| `adchebfun` | 379 | 0 | 0 | 0 |
| `treeVar` | 201 | 0 | 0 | 0 |
| `chebfun2v` | 245 | 0 | 0 | 0 |
| `chebpref` | 38 | 0 | 0 | 0 |
| `fun` | 7 | 0 | 0 | 0 |
| `spherefun` | 519 | 0 | 0 | 0 |

The fourth round reran the 12 required numerical suites with the same graphics exclusions. The totals were 7,023 passes, zero failures, zero errors and seven previously broken checks. The new assertions raised `chebfun` to 2,269 passes and `misc` to 663. A combined-process run exposed a `permute` import conflict between Chebfun and SparseArrays in the ChebFun3 tests. The separate multivariate run passed all 810 ChebFun3 checks.

## Source inventory

### Root

| MATLAB source | Julia counterpart |
| --- | --- |
| `Contents.m` | Package overview in [DESIGN.md](DESIGN.md). |
| `VAeval.m` | `VAeval` in [src/toplevel/misc.jl](src/toplevel/misc.jl#L184) |
| `VAorthog.m` | `VAorthog` in [src/toplevel/misc.jl](src/toplevel/misc.jl#L132) |
| `aaa.m` | `aaa` in [src/chebfun/approx/aaa.jl](src/chebfun/approx/aaa.jl#L94) |
| `aaatrig.m` | `aaatrig` in [src/chebfun/approx/aaatrig.jl](src/chebfun/approx/aaatrig.jl#L31) |
| `abstractQR.m` | `abstractQR` in [src/toplevel/misc.jl](src/toplevel/misc.jl#L232) |
| `bary.m` | `bary` in [src/toplevel/bary.jl](src/toplevel/bary.jl#L8) |
| `baryWeights.m` | `baryWeights` in [src/toplevel/barymat.jl](src/toplevel/barymat.jl#L96) |
| `barymat.m` | `barymat` in [src/toplevel/barymat.jl](src/toplevel/barymat.jl#L12) |
| `besselroots.m` | `besselroots` in [src/toplevel/besselroots.jl](src/toplevel/besselroots.jl#L10) |
| `blowup.m` | `blowup` in [src/chebfun/core/toplevel.jl](src/chebfun/core/toplevel.jl#L64) |
| `cheb2jac.m` | `cheb2jac` in [src/toplevel/jac2jac.jl](src/toplevel/jac2jac.jl#L188) |
| `cheb2leg.m` | `cheb2leg` in [src/toplevel/cheb2leg.jl](src/toplevel/cheb2leg.jl#L32) |
| `chebcoeffs2chebvals.m` | `chebcoeffs2chebvals` in [src/toplevel/coeffconv.jl](src/toplevel/coeffconv.jl#L15) |
| `chebcoeffs2legcoeffs.m` | `chebcoeffs2legcoeffs` in [src/toplevel/coeffconv.jl](src/toplevel/coeffconv.jl#L27) |
| `chebcoeffs2legvals.m` | `chebcoeffs2legvals` in [src/toplevel/coeffconv.jl](src/toplevel/coeffconv.jl#L30) |
| `chebfun2eps.m` | `chebfun2eps` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L44) |
| `chebfun3eps.m` | `chebfun3eps` in [src/chebfun3/constructor.jl](src/chebfun3/constructor.jl#L14) |
| `chebfuneps.m` | `chebfuneps` in [src/toplevel/chebpts.jl](src/toplevel/chebpts.jl#L233) |
| `chebfunroot.m` | `chebfunroot` in [src/chebfun/core/toplevel.jl](src/chebfun/core/toplevel.jl#L159) |
| `chebkind.m` | `chebkind` in [src/toplevel/chebpts.jl](src/toplevel/chebpts.jl#L203) |
| `chebpoly.m` | `chebpoly` in [src/chebfun/calculus/top_polys.jl](src/chebfun/calculus/top_polys.jl#L56) |
| `chebpolyval.m` | `chebpolyval` for numeric points in [src/toplevel/coeffconv.jl](src/toplevel/coeffconv.jl#L152) and for scalar ChebFun inputs in [src/chebfun/calculus/top_chebpolyval.jl](src/chebfun/calculus/top_chebpolyval.jl) |
| `chebpolyvalm.m` | `chebpolyvalm` in [src/toplevel/coeffconv.jl](src/toplevel/coeffconv.jl#L173) |
| `chebpts.m` | `chebpts` in [src/toplevel/chebpts.jl](src/toplevel/chebpts.jl#L21) |
| `chebpts2.m` | `chebpts2` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L18) |
| `chebpts3.m` | `chebpts3` in [src/toplevel/chebpts.jl](src/toplevel/chebpts.jl#L114) |
| `chebtest.m` | [test/runtests.jl](test/runtests.jl) and each component's suite entry point. MATLAB-specific test runner flags and reporting are **MISSING** (436 lines). |
| `chebvals2chebcoeffs.m` | `chebvals2chebcoeffs` in [src/toplevel/coeffconv.jl](src/toplevel/coeffconv.jl#L37) |
| `chebvals2chebvals.m` | `chebvals2chebvals` in [src/toplevel/coeffconv.jl](src/toplevel/coeffconv.jl#L54) |
| `chebvals2legcoeffs.m` | `chebvals2legcoeffs` in [src/toplevel/coeffconv.jl](src/toplevel/coeffconv.jl#L89) |
| `chebvals2legvals.m` | `chebvals2legvals` in [src/toplevel/coeffconv.jl](src/toplevel/coeffconv.jl#L100) |
| `chebvar.m` | `chebvar` in [src/chebfun/struct/chebvar.jl](src/chebfun/struct/chebvar.jl#L50) |
| `conformal.m` | `conformal` in [src/chebfun/linalg/conformal.jl](src/chebfun/linalg/conformal.jl#L43) |
| `conformal2.m` | `conformal2` in [src/chebfun/linalg/conformal.jl](src/chebfun/linalg/conformal.jl#L271) |
| `cumsummat.m` | `cumsummat` in [src/toplevel/diffmat.jl](src/toplevel/diffmat.jl#L470) |
| `dfsroot.m` | `chebfunroot` in [src/chebfun/core/toplevel.jl](src/chebfun/core/toplevel.jl#L159) finds the package root. The DFS-specific alias is **MISSING** (6 lines). |
| `dfstest.m` | [test/runtests.jl](test/runtests.jl) provides component selection and reporting for the DFS suites. MATLAB-specific runner flags and reporting are **MISSING** (269 lines). |
| `diffbarytrig.m` | `diffbarytrig` in [src/toplevel/barytrig.jl](src/toplevel/barytrig.jl#L199) |
| `diffmat.m` | `diffmat` in [src/toplevel/diffmat.jl](src/toplevel/diffmat.jl#L20) |
| `diffrow.m` | `diffrow` in [src/toplevel/diffmat.jl](src/toplevel/diffmat.jl#L437) |
| `fov.m` | `fov` in [src/chebfun/calculus/top_fov.jl](src/chebfun/calculus/top_fov.jl#L43) |
| `gammaratio.m` | `gammaratio` in [src/toplevel/besselroots.jl](src/toplevel/besselroots.jl#L96) |
| `gpr.m` | `gpr` in [src/chebfun/linalg/gpr.jl](src/chebfun/linalg/gpr.jl#L42) |
| `gridsample.m` | `gridsample` in [src/chebfun/calculus/top_gridsample.jl](src/chebfun/calculus/top_gridsample.jl#L22) |
| `hermpoly.m` | `hermpoly` in [src/chebfun/calculus/top_polys.jl](src/chebfun/calculus/top_polys.jl#L385) |
| `hermpts.m` | `hermpts` in [src/toplevel/hermpts.jl](src/toplevel/hermpts.jl#L16) |
| `intmat.m` | `intmat` in [src/toplevel/diffmat.jl](src/toplevel/diffmat.jl#L512) |
| `introw.m` | `introw` in [src/toplevel/diffmat.jl](src/toplevel/diffmat.jl#L542) |
| `isSubset.m` | `isSubset` in [src/chebfun/struct/isSubset.jl](src/chebfun/struct/isSubset.jl#L11) |
| `jac2cheb.m` | `jac2cheb` in [src/toplevel/jac2jac.jl](src/toplevel/jac2jac.jl#L294) |
| `jac2jac.m` | `jac2jac` in [src/toplevel/jac2jac.jl](src/toplevel/jac2jac.jl#L11) |
| `jacpoly.m` | `jacpoly` in [src/chebfun/calculus/top_polys.jl](src/chebfun/calculus/top_polys.jl#L330) |
| `jacpts.m` | `jacpts` in [src/toplevel/jacpts.jl](src/toplevel/jacpts.jl#L15) |
| `lagpoly.m` | `lagpoly` in [src/chebfun/calculus/top_polys.jl](src/chebfun/calculus/top_polys.jl#L433) |
| `lagpts.m` | `lagpts` in [src/toplevel/lagpts.jl](src/toplevel/lagpts.jl#L25) |
| `lebesgue.m` | `lebesgue` in [src/chebfun/calculus/top_lebesgue.jl](src/chebfun/calculus/top_lebesgue.jl#L32) |
| `leg2cheb.m` | `leg2cheb` in [src/toplevel/leg2cheb.jl](src/toplevel/leg2cheb.jl#L14) |
| `legcoeffs2chebcoeffs.m` | `legcoeffs2chebcoeffs` in [src/toplevel/coeffconv.jl](src/toplevel/coeffconv.jl#L112) |
| `legcoeffs2chebvals.m` | `legcoeffs2chebvals` in [src/toplevel/coeffconv.jl](src/toplevel/coeffconv.jl#L120) |
| `legcoeffs2legvals.m` | `legcoeffs2legvals` in [src/toplevel/coeffconv.jl](src/toplevel/coeffconv.jl#L127) |
| `legpoly.m` | `legpoly` in [src/chebfun/calculus/top_polys.jl](src/chebfun/calculus/top_polys.jl#L156) |
| `legpts.m` | `legpts` in [src/toplevel/legpts.jl](src/toplevel/legpts.jl#L17) |
| `legvals2chebcoeffs.m` | `legvals2chebcoeffs` in [src/toplevel/coeffconv.jl](src/toplevel/coeffconv.jl#L130) |
| `legvals2chebvals.m` | `legvals2chebvals` in [src/toplevel/coeffconv.jl](src/toplevel/coeffconv.jl#L136) |
| `legvals2legcoeffs.m` | `legvals2legcoeffs` in [src/toplevel/coeffconv.jl](src/toplevel/coeffconv.jl#L142) |
| `lobpts.m` | `lobpts` in [src/toplevel/quadmisc.jl](src/toplevel/quadmisc.jl#L11) |
| `minimax.m` | `minimax` in [src/chebfun/approx/minimax.jl](src/chebfun/approx/minimax.jl#L35) |
| `outerProd.m` | `outerProd` in [src/chebfun3/misc.jl](src/chebfun3/misc.jl#L714) |
| `padeapprox.m` | `padeapprox` in [src/toplevel/misc.jl](src/toplevel/misc.jl#L16) |
| `paduapts.m` | `paduapts` in [src/toplevel/chebpts.jl](src/toplevel/chebpts.jl#L172) |
| `pdeset.m` | `pdeset` in [src/chebfun/ode/pdeSolve.jl](src/chebfun/ode/pdeSolve.jl#L20) |
| `prz.m` | `prz` in [src/toplevel/barytrig.jl](src/toplevel/barytrig.jl#L74) |
| `prztrig.m` | `prztrig` in [src/toplevel/barytrig.jl](src/toplevel/barytrig.jl#L103) |
| `pswf.m` | `pswf` in [src/toplevel/pswf.jl](src/toplevel/pswf.jl#L17) |
| `pswfpts.m` | `pswfpts` in [src/toplevel/pswf.jl](src/toplevel/pswf.jl#L151) |
| `quasimatrix.m` | `Quasimatrix` in [src/types_core.jl](src/types_core.jl#L114)<br>`quasimatrix` in [src/chebfun/struct/quasimatrix.jl](src/chebfun/struct/quasimatrix.jl#L75) |
| `radaupts.m` | `radaupts` in [src/toplevel/quadmisc.jl](src/toplevel/quadmisc.jl#L52) |
| `randnfun.m` | `randnfun` in [src/chebfun/linalg/randnfun.jl](src/chebfun/linalg/randnfun.jl#L42) |
| `randnfun2.m` | `randnfun2` in [src/chebfun2/poisson.jl](src/chebfun2/poisson.jl#L362) |
| `randnfundisk.m` | `randnfundisk` in [src/diskfun/randnfundisk.jl](src/diskfun/randnfundisk.jl#L13) |
| `randnfunsphere.m` | `randnfunsphere` in [src/spherefun/solvers.jl](src/spherefun/solvers.jl#L547) |
| `ratinterp.m` | `ratinterp` in [src/chebfun/approx/ratinterp.jl](src/chebfun/approx/ratinterp.jl#L29) |
| `resampling.m` | `resampling` in [src/chebfun/core/toplevel.jl](src/chebfun/core/toplevel.jl#L149) |
| `reval.m` | `reval` in [src/toplevel/barytrig.jl](src/toplevel/barytrig.jl#L10) |
| `revaltrig.m` | `revaltrig` in [src/toplevel/barytrig.jl](src/toplevel/barytrig.jl#L36) |
| `seedRNG.m` | `seedRNG` in [src/toplevel/misc.jl](src/toplevel/misc.jl#L303) |
| `sing.m` | `sing` in [src/chebfun/core/toplevel.jl](src/chebfun/core/toplevel.jl#L172) |
| `smoothie.m` | `smoothie` in [src/chebfun/linalg/randnfun.jl](src/chebfun/linalg/randnfun.jl#L173) |
| `splitting.m` | `splitting` in [src/chebfun/core/toplevel.jl](src/chebfun/core/toplevel.jl#L13) |
| `standardChop.m` | `standardChop` in [src/toplevel/standardChop.jl](src/toplevel/standardChop.jl#L7) |
| `trigBary.m` | `trigBary` in [src/toplevel/barytrig.jl](src/toplevel/barytrig.jl#L314) |
| `trigBaryWeights.m` | `trigBaryWeights` in [src/toplevel/barytrig.jl](src/toplevel/barytrig.jl#L411) |
| `trigdouble.m` | `TrigDouble` in [src/chebfun/core/trigdouble.jl](src/chebfun/core/trigdouble.jl#L17)<br>`trigdouble` in [src/chebfun/core/trigdouble.jl](src/chebfun/core/trigdouble.jl#L27) |
| `trigpoly.m` | `trigpoly` in [src/chebfun/calculus/top_polys.jl](src/chebfun/calculus/top_polys.jl#L549) |
| `trigpts.m` | `trigpts` in [src/toplevel/chebpts.jl](src/toplevel/chebpts.jl#L140) |
| `trigratinterp.m` | `trigratinterp` in [src/chebfun/approx/trigratinterp.jl](src/chebfun/approx/trigratinterp.jl#L22) |
| `ultra2ultra.m` | `ultra2ultra` in [src/toplevel/ultra2ultra.jl](src/toplevel/ultra2ultra.jl#L9) |
| `ultracoeffs.m` | `ultracoeffs` in [src/toplevel/ultra2ultra.jl](src/toplevel/ultra2ultra.jl#L37) |
| `ultrapoly.m` | `ultrapoly` in [src/chebfun/calculus/top_polys.jl](src/chebfun/calculus/top_polys.jl#L484) |
| `ultrapts.m` | `ultrapts` in [src/toplevel/ultrapts.jl](src/toplevel/ultrapts.jl#L21) |

### @adchebfun

| MATLAB source | Julia counterpart |
| --- | --- |
| `@adchebfun/adchebfun.m` | `ADChebfun` in [src/chebop/types_ad.jl](src/chebop/types_ad.jl#L25)<br>`adchebfun` in [src/chebop/ad/adchebfun.jl](src/chebop/ad/adchebfun.jl#L118) |
| `@adchebfun/domain.m` | `domain` in [src/chebop/ad/adchebfun.jl](src/chebop/ad/adchebfun.jl#L906) |
| `@adchebfun/taylorTesting.m` | `adchebfun_taylorTesting` in [src/chebop/ad/adchebfun_testing.jl](src/chebop/ad/adchebfun_testing.jl#L33) |
| `@adchebfun/taylorTestingBinary.m` | `adchebfun_taylorTestingBinary` in [src/chebop/ad/adchebfun_testing.jl](src/chebop/ad/adchebfun_testing.jl#L82) |
| `@adchebfun/testUnary.m` | `adchebfun_testUnary` in [src/chebop/ad/adchebfun_testing.jl](src/chebop/ad/adchebfun_testing.jl#L165) |
| `@adchebfun/valueTesting.m` | `adchebfun_valueTesting` in [src/chebop/ad/adchebfun_testing.jl](src/chebop/ad/adchebfun_testing.jl#L193) |
| `@adchebfun/valueTestingBinary.m` | `adchebfun_valueTestingBinary` in [src/chebop/ad/adchebfun_testing.jl](src/chebop/ad/adchebfun_testing.jl#L220) |

### @adchebfun2

| MATLAB source | Julia counterpart |
| --- | --- |
| `@adchebfun2/adchebfun2.m` | `AdChebFun2` in [src/chebfun2/types.jl](src/chebfun2/types.jl#L101)<br>`adchebfun2` in [src/chebfun2/adchebfun2.jl](src/chebfun2/adchebfun2.jl#L17) |

### @ballfun

| MATLAB source | Julia counterpart |
| --- | --- |
| `@ballfun/abs.m` | `abs` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L228) |
| `@ballfun/ballfun.m` | `BallFun` in [src/ballfun/constructor.jl](src/ballfun/constructor.jl#L54)<br>`BallFun` in [src/ballfun/types.jl](src/ballfun/types.jl#L36)<br>`ballfun` in [src/ballfun/constructor.jl](src/ballfun/constructor.jl#L45) |
| `@ballfun/coeffs2vals.m` | `coeffs2vals` in [src/ballfun/transforms.jl](src/ballfun/transforms.jl#L41) |
| `@ballfun/coeffs3.m` | `coeffs3` in [src/ballfun/transforms.jl](src/ballfun/transforms.jl#L123) |
| `@ballfun/compose.m` | `compose` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L189) |
| `@ballfun/conj.m` | `conj` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L252) |
| `@ballfun/constructor.m` | `_ballfun_constructor` in [src/ballfun/constructor.jl](src/ballfun/constructor.jl#L64) |
| `@ballfun/cos.m` | `cos` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L258) |
| `@ballfun/cosh.m` | `cosh` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L260) |
| `@ballfun/diff.m` | `diff` in [src/ballfun/calculus.jl](src/ballfun/calculus.jl#L19) |
| `@ballfun/diskfun.m` | `diskfun` in [src/ballfun/misc.jl](src/ballfun/misc.jl#L317) |
| `@ballfun/disp.m` | `disp` in [src/ballfun/feval.jl](src/ballfun/feval.jl#L568)<br>`show` in [src/ballfun/feval.jl](src/ballfun/feval.jl#L550) |
| `@ballfun/display.m` | `show` in [src/ballfun/feval.jl](src/ballfun/feval.jl#L550) |
| `@ballfun/exp.m` | `exp` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L262) |
| `@ballfun/feval.m` | `feval` in [src/ballfun/feval.jl](src/ballfun/feval.jl#L38) |
| `@ballfun/fevalm.m` | `fevalm` in [src/ballfun/feval.jl](src/ballfun/feval.jl#L177) |
| `@ballfun/get.m` | `get` in [src/ballfun/feval.jl](src/ballfun/feval.jl#L450) |
| `@ballfun/grad.m` | `grad` in [src/ballfun/calculus.jl](src/ballfun/calculus.jl#L168) |
| `@ballfun/gradient.m` | `gradient` in [src/ballfun/calculus.jl](src/ballfun/calculus.jl#L161) |
| `@ballfun/helmholtz.m` | `helmholtz` in [src/ballfun/helmholtz.jl](src/ballfun/helmholtz.jl#L22) |
| `@ballfun/imag.m` | `imag` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L256) |
| `@ballfun/integral.m` | `integral` in [src/ballfun/calculus.jl](src/ballfun/calculus.jl#L386) |
| `@ballfun/isempty.m` | `isempty` in [src/ballfun/feval.jl](src/ballfun/feval.jl#L488) |
| `@ballfun/isequal.m` | `isequal` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L283) |
| `@ballfun/iszero.m` | `iszero` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L291) |
| `@ballfun/lap.m` | `lap` in [src/ballfun/calculus.jl](src/ballfun/calculus.jl#L179) |
| `@ballfun/laplacian.m` | `laplacian` in [src/ballfun/calculus.jl](src/ballfun/calculus.jl#L177) |
| `@ballfun/log.m` | `log` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L264) |
| `@ballfun/mean.m` | `mean` in [src/ballfun/calculus.jl](src/ballfun/calculus.jl#L396) |
| `@ballfun/mean2.m` | `mean2` in [src/ballfun/calculus.jl](src/ballfun/calculus.jl#L414) |
| `@ballfun/mean3.m` | `mean3` in [src/ballfun/calculus.jl](src/ballfun/calculus.jl#L435) |
| `@ballfun/minus.m` | `-` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L89)<br>`minus` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L86) |
| `@ballfun/mrdivide.m` | `/` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L162)<br>`mrdivide` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L161) |
| `@ballfun/mtimes.m` | `mtimes` and `*` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L145). The BallFun/BallFunv overload is in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L361). |
| `@ballfun/norm.m` | `norm` in [src/ballfun/calculus.jl](src/ballfun/calculus.jl#L443) |
| `@ballfun/plus.m` | `+` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L75)<br>`_ballfun_plus` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L21)<br>`plus` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L18) |
| `@ballfun/poisson.m` | `poisson` in [src/ballfun/helmholtz.jl](src/ballfun/helmholtz.jl#L216) |
| `@ballfun/power.m` | `power` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L171) |
| `@ballfun/projectOntoBMCIII.m` | `projectOntoBMCIII` in [src/ballfun/misc.jl](src/ballfun/misc.jl#L427) |
| `@ballfun/real.m` | `real` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L254) |
| `@ballfun/rotate.m` | `rotate` in [src/ballfun/misc.jl](src/ballfun/misc.jl#L104) |
| `@ballfun/sample.m` | `sample` in [src/ballfun/feval.jl](src/ballfun/feval.jl#L519) |
| `@ballfun/simplify.m` | `simplify` in [src/ballfun/transforms.jl](src/ballfun/transforms.jl#L206) |
| `@ballfun/sin.m` | `sin` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L266) |
| `@ballfun/sinh.m` | `sinh` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L268) |
| `@ballfun/size.m` | `size` in [src/ballfun/feval.jl](src/ballfun/feval.jl#L473) |
| `@ballfun/solharm.m` | `ballfun_solharm` in [src/ballfun/misc.jl](src/ballfun/misc.jl#L16) |
| `@ballfun/spherefun.m` | `spherefun` in [src/ballfun/misc.jl](src/ballfun/misc.jl#L403) |
| `@ballfun/sqrt.m` | `sqrt` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L270) |
| `@ballfun/subsref.m` | `subsref` in [src/ballfun/feval.jl](src/ballfun/feval.jl#L340) |
| `@ballfun/sum.m` | `sum` in [src/ballfun/calculus.jl](src/ballfun/calculus.jl#L213) |
| `@ballfun/sum2.m` | `sum2` in [src/ballfun/calculus.jl](src/ballfun/calculus.jl#L277) |
| `@ballfun/sum3.m` | `sum3` in [src/ballfun/calculus.jl](src/ballfun/calculus.jl#L337) |
| `@ballfun/tan.m` | `tan` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L272) |
| `@ballfun/tanh.m` | `tanh` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L274) |
| `@ballfun/times.m` | `times` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L122), with a BallFun/BallFunv overload in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L313). |
| `@ballfun/uminus.m` | `uminus` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L99)<br>`-` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L104) |
| `@ballfun/uplus.m` | `uplus` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L111)<br>`+` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L112) |
| `@ballfun/vals2coeffs.m` | `vals2coeffs` in [src/ballfun/transforms.jl](src/ballfun/transforms.jl#L83) |
| `@ballfun/vertcat.m` | `vcat` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L311)<br>`vertcat` in [src/ballfun/arith.jl](src/ballfun/arith.jl#L300) |
| `@ballfun/vscale.m` | `vscale` in [src/ballfun/feval.jl](src/ballfun/feval.jl#L497) |

### @ballfunv

| MATLAB source | Julia counterpart |
| --- | --- |
| `@ballfunv/HelmholtzDecomposition.m` | `HelmholtzDecomposition` in [src/ballfun/ptdecomposition.jl](src/ballfun/ptdecomposition.jl#L232) |
| `@ballfunv/PT2ballfunv.m` | `ballfunv_PT2ballfunv` in [src/ballfun/ptdecomposition.jl](src/ballfun/ptdecomposition.jl#L16) |
| `@ballfunv/PTdecomposition.m` | `PTdecomposition` in [src/ballfun/ptdecomposition.jl](src/ballfun/ptdecomposition.jl#L92) |
| `@ballfunv/ballfunv.m` | `BallFunv` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L54)<br>`BallFunv` in [src/ballfun/types.jl](src/ballfun/types.jl#L49)<br>`ballfunv` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L17) |
| `@ballfunv/conj.m` | `conj` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L389) |
| `@ballfunv/cross.m` | `cross` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L434) |
| `@ballfunv/curl.m` | `curl` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L464) |
| `@ballfunv/disp.m` | `disp` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L521)<br>`show` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L507) |
| `@ballfunv/display.m` | `show` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L507) |
| `@ballfunv/div.m` | `div` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L487) |
| `@ballfunv/divergence.m` | `divergence` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L479) |
| `@ballfunv/dot.m` | `dot` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L450) |
| `@ballfunv/feval.m` | `feval` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L127) |
| `@ballfunv/fevalm.m` | `fevalm` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L144) |
| `@ballfunv/get.m` | `get` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L93) |
| `@ballfunv/imag.m` | `imag` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L405) |
| `@ballfunv/isempty.m` | `isempty` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L63) |
| `@ballfunv/isequal.m` | `isequal` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L117) |
| `@ballfunv/iszero.m` | `iszero` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L108) |
| `@ballfunv/laplacian.m` | `laplacian` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L494) |
| `@ballfunv/minus.m` | `-` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L282)<br>`minus` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L279) |
| `@ballfunv/mrdivide.m` | `/` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L371)<br>`mrdivide` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L370) |
| `@ballfunv/mtimes.m` | `*` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L360)<br>`_ballfunv_mtimes` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L340)<br>`mtimes` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L338) |
| `@ballfunv/norm.m` | `norm` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L419) |
| `@ballfunv/plus.m` | `+` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L270)<br>`_ballfunv_plus` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L236)<br>`plus` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L233) |
| `@ballfunv/power.m` | `power` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L379) |
| `@ballfunv/real.m` | `real` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L397) |
| `@ballfunv/size.m` | `size` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L76) |
| `@ballfunv/subsref.m` | `subsref` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L199)<br>`subsref` in [src/ballfun/feval.jl](src/ballfun/feval.jl#L355) |
| `@ballfunv/times.m` | `*` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L360)<br>`_ballfunv_times` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L313)<br>`times` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L310) |
| `@ballfunv/uminus.m` | `-` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L282)<br>`uminus` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L291) |
| `@ballfunv/uplus.m` | `+` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L270)<br>`uplus` in [src/ballfun/ballfunv.jl](src/ballfun/ballfunv.jl#L301) |

### @blockCoeff

| MATLAB source | Julia counterpart |
| --- | --- |
| `@blockCoeff/blockCoeff.m` | `BlockCoeff` in [src/linop/types.jl](src/linop/types.jl#L72)<br>`blockCoeff` in [src/linop/blockcoeff.jl](src/linop/blockcoeff.jl#L15) |

### @blockFunction

| MATLAB source | Julia counterpart |
| --- | --- |
| `@blockFunction/blockFunction.m` | `BlockFunction` in [src/linop/types.jl](src/linop/types.jl#L60)<br>`blockFunction` in [src/linop/blockfunction.jl](src/linop/blockfunction.jl#L15) |
| `@blockFunction/fred.m` | `fred` in [src/linop/blockfunction.jl](src/linop/blockfunction.jl#L127) |
| `@blockFunction/volt.m` | `volt` in [src/linop/blockfunction.jl](src/linop/blockfunction.jl#L153) |

### @bndfun

| MATLAB source | Julia counterpart |
| --- | --- |
| `@bndfun/bndfun.m` | `bndfun` in [src/classicfun/bndfun.jl](src/classicfun/bndfun.jl#L13) |
| `@bndfun/changeMap.m` | `changeMap` in [src/classicfun/bndfun.jl](src/classicfun/bndfun.jl#L72) |
| `@bndfun/circconv.m` | `circconv` in [src/classicfun/bndfun.jl](src/classicfun/bndfun.jl#L80) |
| `@bndfun/compose.m` | `compose` in [src/classicfun/bndfun.jl](src/classicfun/bndfun.jl#L92) |
| `@bndfun/conv.m` | `conv` in [src/classicfun/bndfun.jl](src/classicfun/bndfun.jl#L492) |
| `@bndfun/createMap.m` | `createMap` in [src/classicfun/bndfun.jl](src/classicfun/bndfun.jl#L64) |
| `@bndfun/cumsum.m` | `cumsum` in [src/classicfun/bndfun.jl](src/classicfun/bndfun.jl#L130) |
| `@bndfun/diff.m` | `diff` in [src/classicfun/bndfun.jl](src/classicfun/bndfun.jl#L169) |
| `@bndfun/feval.m` | `feval` in [src/classicfun/bndfun.jl](src/classicfun/bndfun.jl#L186) |
| `@bndfun/flipud.m` | `flipud` in [src/classicfun/bndfun.jl](src/classicfun/bndfun.jl#L195) |
| `@bndfun/fracInt.m` | `fracInt` in [src/classicfun/bndfun.jl](src/classicfun/bndfun.jl#L198) |
| `@bndfun/innerProduct.m` | `innerProduct` in [src/classicfun/bndfun.jl](src/classicfun/bndfun.jl#L214) |
| `@bndfun/make.m` | `make` in [src/classicfun/bndfun.jl](src/classicfun/bndfun.jl#L61) |
| `@bndfun/mldivide.m` | `\` in [src/classicfun/bndfun.jl](src/classicfun/bndfun.jl#L243)<br>`mldivide` in [src/classicfun/bndfun.jl](src/classicfun/bndfun.jl#L237) |
| `@bndfun/mrdivide.m` | `/` in [src/classicfun/bndfun.jl](src/classicfun/bndfun.jl#L286)<br>`mrdivide` in [src/classicfun/bndfun.jl](src/classicfun/bndfun.jl#L253) |
| `@bndfun/poly.m` | `poly` in [src/classicfun/bndfun.jl](src/classicfun/bndfun.jl#L345) |
| `@bndfun/qr.m` | `qr` in [src/classicfun/bndfun.jl](src/classicfun/bndfun.jl#L384) |
| `@bndfun/restrict.m` | `restrict` in [src/classicfun/bndfun.jl](src/classicfun/bndfun.jl#L418) |
| `@bndfun/sum.m` | `sum` in [src/classicfun/bndfun.jl](src/classicfun/bndfun.jl#L471) |

### @chebcolloc

| MATLAB source | Julia counterpart |
| --- | --- |
| `@chebcolloc/baryDiffMat.m` | `chebcolloc_baryDiffMat` in [src/toplevel/colloc.jl](src/toplevel/colloc.jl#L16) |
| `@chebcolloc/chebcolloc.m` | `ChebColloc` in [src/linop/types.jl](src/linop/types.jl#L147), with `_valsDiscretization_init` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L5) |
| `@chebcolloc/compose.m` | `compose` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L346) |
| `@chebcolloc/cumsum.m` | `cumsum` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L374) |
| `@chebcolloc/diff.m` | `diff` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L403) |
| `@chebcolloc/feval.m` | `feval` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L428) |
| `@chebcolloc/fred.m` | `fred` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L446) |
| `@chebcolloc/getExpmDimAdjust.m` | `getExpmDimAdjust` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L461) |
| `@chebcolloc/inner.m` | `inner` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L471) |
| `@chebcolloc/reduce.m` | `reduce` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L483) |
| `@chebcolloc/sum.m` | `sum` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L531) |
| `@chebcolloc/volt.m` | `volt` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L542) |

### @chebcolloc1

| MATLAB source | Julia counterpart |
| --- | --- |
| `@chebcolloc1/chebcolloc1.m` | `ChebColloc1` in [src/linop/types.jl](src/linop/types.jl#L159)<br>`ChebColloc1` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L57)<br>`chebcolloc1` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L40) |
| `@chebcolloc1/equationPoints.m` | `equationPoints` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L583) (inherited) |
| `@chebcolloc1/functionPoints.m` | `functionPoints` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L593) |
| `@chebcolloc1/toFunctionIn.m` | `toFunctionIn` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L609) (inherited) |
| `@chebcolloc1/toFunctionOut.m` | `toFunctionOut` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L625) (inherited) |
| `@chebcolloc1/toValues.m` | `toValues` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L666) |

### @chebcolloc2

| MATLAB source | Julia counterpart |
| --- | --- |
| `@chebcolloc2/chebcolloc2.m` | `ChebColloc2` in [src/linop/types.jl](src/linop/types.jl#L174)<br>`ChebColloc2` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L61)<br>`chebcolloc2` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L32) |
| `@chebcolloc2/equationPoints.m` | `equationPoints` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L583) (inherited) |
| `@chebcolloc2/functionPoints.m` | `functionPoints` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L595) |
| `@chebcolloc2/toFunctionIn.m` | `toFunctionIn` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L609) (inherited) |
| `@chebcolloc2/toFunctionOut.m` | `toFunctionOut` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L625) (inherited) |
| `@chebcolloc2/toValues.m` | `toValues` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L673) |

### @chebdouble

| MATLAB source | Julia counterpart |
| --- | --- |
| `@chebdouble/chebdouble.m` | `ChebDouble` in [src/linop/types.jl](src/linop/types.jl#L239)<br>`chebdouble` in [src/linop/chebdouble.jl](src/linop/chebdouble.jl#L15) |

### @chebfun

| MATLAB source | Julia counterpart |
| --- | --- |
| `@chebfun/abs.m` | `abs` in [src/chebfun/arith/abs.jl](src/chebfun/arith/abs.jl#L10) |
| `@chebfun/acos.m` | `acos` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/acosd.m` | `acosd` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/acosh.m` | `acosh` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/acot.m` | `acot` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/acotd.m` | `acotd` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/acoth.m` | `acoth` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/acsc.m` | `acsc` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/acscd.m` | `acscd` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/acsch.m` | `acsch` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/addBreaks.m` | `addBreaks` in [src/chebfun/core/breaks.jl](src/chebfun/core/breaks.jl#L209) |
| `@chebfun/addBreaksAtRoots.m` | `addBreaksAtRoots` in [src/chebfun/core/breaks.jl](src/chebfun/core/breaks.jl#L243) |
| `@chebfun/airy.m` | `airy` in [src/chebfun/arith/bessel.jl](src/chebfun/arith/bessel.jl#L164) |
| `@chebfun/all.m` | `all` in [src/chebfun/arith/logical.jl](src/chebfun/arith/logical.jl#L297) |
| `@chebfun/and.m` | `&` in [src/chebfun/arith/logical.jl](src/chebfun/arith/logical.jl#L41)<br>`and` in [src/chebfun/arith/logical.jl](src/chebfun/arith/logical.jl#L18) |
| `@chebfun/angle.m` | `angle` in [src/chebfun/arith/complex.jl](src/chebfun/arith/complex.jl#L78) |
| `@chebfun/any.m` | `any` in [src/chebfun/arith/logical.jl](src/chebfun/arith/logical.jl#L247) |
| `@chebfun/arcLength.m` | `arcLength` in [src/chebfun/calculus/fraccalc.jl](src/chebfun/calculus/fraccalc.jl#L96) |
| `@chebfun/area.m` | `area` in [src/chebfun/calculus/fraccalc.jl](src/chebfun/calculus/fraccalc.jl#L139) |
| `@chebfun/asec.m` | `asec` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/asecd.m` | `asecd` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/asech.m` | `asech` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/asin.m` | `asin` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/asind.m` | `asind` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/asinh.m` | `asinh` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/assignColumns.m` | `assignColumns` in [src/chebfun/struct/columns.jl](src/chebfun/struct/columns.jl#L63) |
| `@chebfun/atan.m` | `atan` in [src/chebfun/arith/complex.jl](src/chebfun/arith/complex.jl#L116)<br>`atan` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/atan2.m` | `atan2` in [src/chebfun/arith/complex.jl](src/chebfun/arith/complex.jl#L102) |
| `@chebfun/atan2d.m` | `atan2d` in [src/chebfun/arith/complex.jl](src/chebfun/arith/complex.jl#L172) |
| `@chebfun/atand.m` | `atand` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/atanh.m` | `atanh` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/besselh.m` | `besselh` in [src/chebfun/arith/bessel.jl](src/chebfun/arith/bessel.jl#L131) |
| `@chebfun/besseli.m` | `besseli` in [src/chebfun/arith/bessel.jl](src/chebfun/arith/bessel.jl#L118) |
| `@chebfun/besselj.m` | `besselj` in [src/chebfun/arith/bessel.jl](src/chebfun/arith/bessel.jl#L14) |
| `@chebfun/besselk.m` | `besselk` in [src/chebfun/arith/bessel.jl](src/chebfun/arith/bessel.jl#L91) |
| `@chebfun/bessely.m` | `bessely` in [src/chebfun/arith/bessel.jl](src/chebfun/arith/bessel.jl#L63) |
| `@chebfun/bvp4c.m` | `bvp4c` in [src/chebfun/ode/odesolvers.jl](src/chebfun/ode/odesolvers.jl#L250) |
| `@chebfun/bvp5c.m` | `bvp5c` in [src/chebfun/ode/odesolvers.jl](src/chebfun/ode/odesolvers.jl#L259) |
| `@chebfun/cat.m` | `_chebfun_cat` in [src/chebfun/core/cat.jl](src/chebfun/core/cat.jl#L167)<br>`cat` in [src/chebfun/core/cat.jl](src/chebfun/core/cat.jl#L180) |
| `@chebfun/ceil.m` | `ceil` in [src/chebfun/arith/rounding.jl](src/chebfun/arith/rounding.jl#L56) |
| `@chebfun/cell2quasi.m` | `chebfun_cell2quasi` in [src/chebfun/struct/columns.jl](src/chebfun/struct/columns.jl#L321) |
| `@chebfun/cf.m` | `cf` in [src/chebfun/approx/cf.jl](src/chebfun/approx/cf.jl#L25) |
| `@chebfun/changeTech.m` | `changeTech` in [src/chebfun/core/misc.jl](src/chebfun/core/misc.jl#L10) |
| `@chebfun/cheb2cell.m` | `cheb2cell` in [src/chebfun/struct/columns.jl](src/chebfun/struct/columns.jl#L310) |
| `@chebfun/cheb2quasi.m` | `cheb2quasi` in [src/chebfun/struct/columns.jl](src/chebfun/struct/columns.jl#L375) |
| `@chebfun/chebcoeffs.m` | `chebcoeffs` in [src/chebfun/calculus/coeffs.jl](src/chebfun/calculus/coeffs.jl#L22) |
| `@chebfun/chebfun.m` | `ChebFun` in [src/chebfun/core/chebfun.jl](src/chebfun/core/chebfun.jl#L120)<br>`chebfun` in [src/chebfun/core/chebfun.jl](src/chebfun/core/chebfun.jl#L48) |
| `@chebfun/chebpade.m` | `chebpade` in [src/chebfun/approx/chebpade.jl](src/chebfun/approx/chebpade.jl#L19) |
| `@chebfun/chebpoly.m` | `chebpoly` in [src/chebfun/calculus/coeffs.jl](src/chebfun/calculus/coeffs.jl#L107) |
| `@chebfun/chebtune.m` | `chebtune` in [src/chebfun/struct/misc.jl](src/chebfun/struct/misc.jl#L298) |
| `@chebfun/circconv.m` | `circconv` in [src/chebfun/calculus/conv.jl](src/chebfun/calculus/conv.jl#L303) |
| `@chebfun/complex.m` | `complex` in [src/chebfun/arith/complex.jl](src/chebfun/arith/complex.jl#L51) |
| `@chebfun/compose.m` | `compose` in [src/chebfun/arith/compose.jl](src/chebfun/arith/compose.jl#L28) |
| `@chebfun/cond.m` | `cond` in [src/chebfun/linalg/svd.jl](src/chebfun/linalg/svd.jl#L195) |
| `@chebfun/conj.m` | `conj` in [src/chebfun/arith/complex.jl](src/chebfun/arith/complex.jl#L37) |
| `@chebfun/constructODEsol.m` | `chebfun_constructODEsol` in [src/chebfun/ode/odesolvers.jl](src/chebfun/ode/odesolvers.jl#L71) |
| `@chebfun/constructor.m` | `chebfun_constructor` in [src/chebfun/core/constructor.jl](src/chebfun/core/constructor.jl#L21) |
| `@chebfun/conv.m` | `conv` in [src/chebfun/calculus/conv.jl](src/chebfun/calculus/conv.jl#L20) |
| `@chebfun/cos.m` | `cos` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/cosd.m` | `cosd` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/cosh.m` | `cosh` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/cot.m` | `cot` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/cotd.m` | `cotd` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/coth.m` | `coth` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/cov.m` | `cov` in [src/chebfun/calculus/stats.jl](src/chebfun/calculus/stats.jl#L96) |
| `@chebfun/csc.m` | `csc` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/cscd.m` | `cscd` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/csch.m` | `csch` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/ctranspose.m` | `adjoint` in [src/chebfun/struct/transpose.jl](src/chebfun/struct/transpose.jl#L21)<br>`ctranspose` in [src/chebfun/struct/transpose.jl](src/chebfun/struct/transpose.jl#L23) |
| `@chebfun/cummax.m` | `cummax` in [src/chebfun/arith/max.jl](src/chebfun/arith/max.jl#L294) |
| `@chebfun/cummin.m` | `cummin` in [src/chebfun/arith/max.jl](src/chebfun/arith/max.jl#L348) |
| `@chebfun/cumprod.m` | `cumprod` in [src/chebfun/calculus/stats.jl](src/chebfun/calculus/stats.jl#L192) |
| `@chebfun/cumsum.m` | `cumsum` in [src/chebfun/calculus/cumsum.jl](src/chebfun/calculus/cumsum.jl#L17) |
| `@chebfun/dct.m` | `_chebfun_dct` in [src/toplevel/transforms.jl](src/toplevel/transforms.jl#L21)<br>`chebfun_dct` in [src/toplevel/transforms.jl](src/toplevel/transforms.jl#L19) |
| `@chebfun/define.m` | `define` in [src/chebfun/core/define.jl](src/chebfun/core/define.jl#L9) |
| `@chebfun/defineInterval.m` | `defineInterval` in [src/chebfun/core/define.jl](src/chebfun/core/define.jl#L22) |
| `@chebfun/definePoint.m` | `definePoint` in [src/chebfun/core/define.jl](src/chebfun/core/define.jl#L136) |
| `@chebfun/deflationFun.m` | `deflationFun` in [src/chebfun/ode/quantumstates.jl](src/chebfun/ode/quantumstates.jl#L148) |
| `@chebfun/deriv.m` | `deriv` in [src/chebfun/struct/misc.jl](src/chebfun/struct/misc.jl#L188) |
| `@chebfun/diag.m` | `diag` in [src/chebfun/calculus/polys.jl](src/chebfun/calculus/polys.jl#L406)<br>`diag` in [src/chebfun/struct/domain.jl](src/chebfun/struct/domain.jl#L254) |
| `@chebfun/diff.m` | `diff` in [src/chebfun/calculus/diff.jl](src/chebfun/calculus/diff.jl#L15) |
| `@chebfun/dimCheck.m` | `dimCheck` in [src/chebfun/struct/queries.jl](src/chebfun/struct/queries.jl#L16) |
| `@chebfun/dirac.m` | `dirac` in [src/chebfun/struct/misc.jl](src/chebfun/struct/misc.jl#L43) |
| `@chebfun/disp.m` | `disp` in [src/chebfun/struct/display.jl](src/chebfun/struct/display.jl#L18)<br>`show` in [src/chebfun/struct/display.jl](src/chebfun/struct/display.jl#L152) |
| `@chebfun/dispData.m` | `dispData` in [src/chebfun/struct/display.jl](src/chebfun/struct/display.jl#L119) |
| `@chebfun/display.m` | `show` in [src/chebfun/struct/display.jl](src/chebfun/struct/display.jl#L152) |
| `@chebfun/dlt.m` | `chebfun_dlt` in [src/toplevel/transforms.jl](src/toplevel/transforms.jl#L309) |
| `@chebfun/domain.m` | `domain` in [src/chebfun/core/domain.jl](src/chebfun/core/domain.jl#L12) |
| `@chebfun/domainCheck.m` | `domainCheck` in [src/chebfun/core/domain.jl](src/chebfun/core/domain.jl#L41) |
| `@chebfun/dst.m` | `_chebfun_dst` in [src/toplevel/transforms.jl](src/toplevel/transforms.jl#L117)<br>`chebfun_dst` in [src/toplevel/transforms.jl](src/toplevel/transforms.jl#L115) |
| `@chebfun/eigs.m` | Documentation-only forwarding file. `eigs(::ChebOp, ...)` in [src/chebop/chebop/eigs.jl](src/chebop/chebop/eigs.jl) |
| `@chebfun/ellipj.m` | `ellipj` in [src/chebop/ad/adchebfun.jl](src/chebop/ad/adchebfun.jl#L491) |
| `@chebfun/ellipke.m` | `ellipke` in [src/chebfun/arith/ellip.jl](src/chebfun/arith/ellip.jl#L107) |
| `@chebfun/end.m` | `_chebfun_end` in [src/chebfun/core/subsref.jl](src/chebfun/core/subsref.jl#L214)<br>`lastindex` in [src/chebfun/core/subsref.jl](src/chebfun/core/subsref.jl#L211) |
| `@chebfun/eq.m` | `eq` in [src/chebfun/arith/logical.jl](src/chebfun/arith/logical.jl#L93) |
| `@chebfun/erf.m` | `erf` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L63) |
| `@chebfun/erfc.m` | `erfc` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L63) |
| `@chebfun/erfcinv.m` | `erfcinv` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L63) |
| `@chebfun/erfcx.m` | `erfcx` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/erfinv.m` | `erfinv` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L63) |
| `@chebfun/exp.m` | `exp` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/expm.m` | Documentation-only forwarding file. `expm(::ChebOp, ...)` in [src/chebop/chebop/eigs.jl](src/chebop/chebop/eigs.jl) |
| `@chebfun/expm1.m` | `expm1` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/extractColumns.m` | `extractColumns` in [src/chebfun/struct/columns.jl](src/chebfun/struct/columns.jl#L22) |
| `@chebfun/feval.m` | `feval` in [src/chebfun/core/feval.jl](src/chebfun/core/feval.jl#L20)<br>`feval` in [src/diskfun/diskfun.jl](src/diskfun/diskfun.jl#L87) |
| `@chebfun/find.m` | `find` in [src/chebfun/calculus/polys.jl](src/chebfun/calculus/polys.jl#L323) |
| `@chebfun/fix.m` | `fix` in [src/chebfun/arith/rounding.jl](src/chebfun/arith/rounding.jl#L70) |
| `@chebfun/fliplr.m` | `fliplr` in [src/chebfun/struct/flip.jl](src/chebfun/struct/flip.jl#L10) |
| `@chebfun/flipud.m` | `flipud` in [src/chebfun/struct/flip.jl](src/chebfun/struct/flip.jl#L41) |
| `@chebfun/floor.m` | `floor` in [src/chebfun/arith/rounding.jl](src/chebfun/arith/rounding.jl#L49) |
| `@chebfun/fracDiff.m` | `fracDiff` in [src/chebfun/calculus/fraccalc.jl](src/chebfun/calculus/fraccalc.jl#L12) |
| `@chebfun/fracInt.m` | `fracInt` in [src/chebfun/calculus/fraccalc.jl](src/chebfun/calculus/fraccalc.jl#L53) |
| `@chebfun/fred.m` | `fred` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L425) |
| `@chebfun/fzero.m` | `fzero` in [src/chebfun/calculus/polys.jl](src/chebfun/calculus/polys.jl#L413) |
| `@chebfun/gamma.m` | `gamma` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/ge.m` | `ge` in [src/chebfun/arith/logical.jl](src/chebfun/arith/logical.jl#L231) |
| `@chebfun/get.m` | `get` in [src/chebfun/core/get.jl](src/chebfun/core/get.jl#L24)<br>`getproperty` in [src/chebfun/core/subsref.jl](src/chebfun/core/subsref.jl#L290) |
| `@chebfun/getRootsForBreaks.m` | `getRootsForBreaks` in [src/chebfun/core/breaks.jl](src/chebfun/core/breaks.jl#L289) |
| `@chebfun/getValuesAtBreakpoints.m` | `chebfun_getValuesAtBreakpoints` in [src/chebfun/core/breaks.jl](src/chebfun/core/breaks.jl#L16) |
| `@chebfun/gmres.m` | `gmres` in [src/chebfun/linalg/gmres.jl](src/chebfun/linalg/gmres.jl#L38) |
| `@chebfun/gt.m` | `gt` in [src/chebfun/arith/logical.jl](src/chebfun/arith/logical.jl#L224) |
| `@chebfun/heaviside.m` | `heaviside` in [src/chebfun/arith/abs.jl](src/chebfun/arith/abs.jl#L61) |
| `@chebfun/horzcat.m` | `_chebfun_horzcat` in [src/chebfun/core/cat.jl](src/chebfun/core/cat.jl#L18)<br>`hcat` in [src/chebfun/core/cat.jl](src/chebfun/core/cat.jl#L193)<br>`horzcat` in [src/chebfun/core/cat.jl](src/chebfun/core/cat.jl#L189) |
| `@chebfun/hscale.m` | `hscale` in [src/chebfun/struct/queries.jl](src/chebfun/struct/queries.jl#L151) |
| `@chebfun/hypot.m` | `hypot` in [src/chebfun/arith/complex.jl](src/chebfun/arith/complex.jl#L86) |
| `@chebfun/idct.m` | `_chebfun_idct` in [src/toplevel/transforms.jl](src/toplevel/transforms.jl#L76)<br>`chebfun_idct` in [src/toplevel/transforms.jl](src/toplevel/transforms.jl#L74) |
| `@chebfun/idlt.m` | `chebfun_idlt` in [src/toplevel/transforms.jl](src/toplevel/transforms.jl#L404) |
| `@chebfun/idst.m` | `_chebfun_idst` in [src/toplevel/transforms.jl](src/toplevel/transforms.jl#L171)<br>`chebfun_idst` in [src/toplevel/transforms.jl](src/toplevel/transforms.jl#L169) |
| `@chebfun/imag.m` | `imag` in [src/chebfun/arith/complex.jl](src/chebfun/arith/complex.jl#L23) |
| `@chebfun/innerProduct.m` | `innerProduct` in [src/chebfun/calculus/norm.jl](src/chebfun/calculus/norm.jl#L150) |
| `@chebfun/integral.m` | `integral` in [src/chebfun/calculus/stats.jl](src/chebfun/calculus/stats.jl#L204) |
| `@chebfun/interp1.m` | `chebfun_interp1` in [src/chebfun/linalg/interp1.jl](src/chebfun/linalg/interp1.jl#L53) |
| `@chebfun/inufft.m` | `chebfun_inufft` in [src/toplevel/nufft.jl](src/toplevel/nufft.jl#L176) |
| `@chebfun/inv.m` | `inv` in [src/chebfun/linalg/inv.jl](src/chebfun/linalg/inv.jl#L37) |
| `@chebfun/isPeriodicTech.m` | `isPeriodicTech` in [src/chebfun/struct/queries.jl](src/chebfun/struct/queries.jl#L426) |
| `@chebfun/isQuasi.m` | `isQuasi` in [src/chebfun/struct/queries.jl](src/chebfun/struct/queries.jl#L418) |
| `@chebfun/isdelta.m` | `isdelta` in [src/chebfun/struct/queries.jl](src/chebfun/struct/queries.jl#L410) |
| `@chebfun/isempty.m` | `isempty` in [src/chebfun/struct/queries.jl](src/chebfun/struct/queries.jl#L123) |
| `@chebfun/isequal.m` | `isequal` in [src/chebfun/struct/queries.jl](src/chebfun/struct/queries.jl#L223) |
| `@chebfun/isfinite.m` | `isfinite` in [src/chebfun/struct/queries.jl](src/chebfun/struct/queries.jl#L277) |
| `@chebfun/ishappy.m` | `ishappy` in [src/chebfun/struct/queries.jl](src/chebfun/struct/queries.jl#L136) |
| `@chebfun/isinf.m` | `isinf` in [src/chebfun/struct/queries.jl](src/chebfun/struct/queries.jl#L301) |
| `@chebfun/isnan.m` | `isnan` in [src/chebfun/struct/queries.jl](src/chebfun/struct/queries.jl#L309) |
| `@chebfun/isreal.m` | `isreal` in [src/chebfun/struct/queries.jl](src/chebfun/struct/queries.jl#L340) |
| `@chebfun/issing.m` | `issing` in [src/chebfun/struct/queries.jl](src/chebfun/struct/queries.jl#L364) |
| `@chebfun/iszero.m` | `iszero` in [src/chebfun/struct/queries.jl](src/chebfun/struct/queries.jl#L375) |
| `@chebfun/jaccoeffs.m` | `jaccoeffs` in [src/chebfun/calculus/coeffs.jl](src/chebfun/calculus/coeffs.jl#L303) |
| `@chebfun/join.m` | `join` in [src/chebfun/core/domain.jl](src/chebfun/core/domain.jl#L530) |
| `@chebfun/jump.m` | `jump` in [src/chebfun/struct/misc.jl](src/chebfun/struct/misc.jl#L12) |
| `@chebfun/kron.m` | `kron` in [src/chebfun/calculus/polys.jl](src/chebfun/calculus/polys.jl#L361) |
| `@chebfun/lagrange.m` | `chebfun_lagrange` in [src/chebfun/linalg/interp1.jl](src/chebfun/linalg/interp1.jl#L301) |
| `@chebfun/ldivide.m` | `ldivide` in [src/chebfun/arith/rdivide.jl](src/chebfun/arith/rdivide.jl#L175) |
| `@chebfun/le.m` | `le` in [src/chebfun/arith/logical.jl](src/chebfun/arith/logical.jl#L194) |
| `@chebfun/legcoeffs.m` | `legcoeffs` in [src/chebfun/calculus/coeffs.jl](src/chebfun/calculus/coeffs.jl#L232) |
| `@chebfun/length.m` | `length` in [src/chebfun/struct/queries.jl](src/chebfun/struct/queries.jl#L65) |
| `@chebfun/log.m` | `log` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L82) |
| `@chebfun/log10.m` | `log10` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L82) |
| `@chebfun/log1p.m` | `log1p` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L98) |
| `@chebfun/log2.m` | `log2` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L82) |
| `@chebfun/logical.m` | `logical` in [src/chebfun/struct/misc.jl](src/chebfun/struct/misc.jl#L160) |
| `@chebfun/lt.m` | `lt` in [src/chebfun/arith/logical.jl](src/chebfun/arith/logical.jl#L164) |
| `@chebfun/lu.m` | `lu` in [src/chebfun/linalg/lu.jl](src/chebfun/linalg/lu.jl#L19) |
| `@chebfun/mat2cell.m` | `mat2cell` in [src/chebfun/struct/columns.jl](src/chebfun/struct/columns.jl#L178) |
| `@chebfun/max.m` | `findmax` in [src/chebfun/arith/max.jl](src/chebfun/arith/max.jl#L249)<br>`max` in [src/chebfun/arith/max.jl](src/chebfun/arith/max.jl#L272)<br>`maximum` in [src/chebfun/arith/max.jl](src/chebfun/arith/max.jl#L271) |
| `@chebfun/mean.m` | `mean` in [src/chebfun/calculus/stats.jl](src/chebfun/calculus/stats.jl#L15) |
| `@chebfun/measure.m` | `measure` in [src/chebfun/struct/measure.jl](src/chebfun/struct/measure.jl#L12) |
| `@chebfun/merge.m` | `merge` in [src/chebfun/core/domain.jl](src/chebfun/core/domain.jl#L406) |
| `@chebfun/min.m` | `findmin` in [src/chebfun/arith/max.jl](src/chebfun/arith/max.jl#L249)<br>`min` in [src/chebfun/arith/max.jl](src/chebfun/arith/max.jl#L272)<br>`minimum` in [src/chebfun/arith/max.jl](src/chebfun/arith/max.jl#L271) |
| `@chebfun/minandmax.m` | `minandmax` in [src/chebfun/arith/max.jl](src/chebfun/arith/max.jl#L139) |
| `@chebfun/minus.m` | `-` in [src/chebfun/arith/plus.jl](src/chebfun/arith/plus.jl#L116)<br>`minus` in [src/chebfun/arith/plus.jl](src/chebfun/arith/plus.jl#L86) |
| `@chebfun/mldivide.m` | `\` in [src/chebfun/linalg/mldivide.jl](src/chebfun/linalg/mldivide.jl#L131)<br>`mldivide` in [src/chebfun/linalg/mldivide.jl](src/chebfun/linalg/mldivide.jl#L21) |
| `@chebfun/mod.m` | `mod` in [src/chebfun/arith/rounding.jl](src/chebfun/arith/rounding.jl#L86) |
| `@chebfun/mpower.m` | `^` in [src/chebfun/arith/power.jl](src/chebfun/arith/power.jl#L150)<br>`mpower` in [src/chebfun/arith/power.jl](src/chebfun/arith/power.jl#L146) |
| `@chebfun/mrdivide.m` | `/` in [src/chebfun/linalg/mldivide.jl](src/chebfun/linalg/mldivide.jl#L134)<br>`mrdivide` in [src/chebfun/linalg/mldivide.jl](src/chebfun/linalg/mldivide.jl#L67) |
| `@chebfun/mtimes.m` | `*` in [src/chebfun/arith/times.jl](src/chebfun/arith/times.jl#L155)<br>`mtimes` in [src/chebfun/arith/times.jl](src/chebfun/arith/times.jl#L95) |
| `@chebfun/nchoosek.m` | `nchoosek` in [src/chebfun/arith/misc.jl](src/chebfun/arith/misc.jl#L9) |
| `@chebfun/ndct.m` | `chebfun_ndct` in [src/toplevel/transforms.jl](src/toplevel/transforms.jl#L207) |
| `@chebfun/ne.m` | `ne` in [src/chebfun/arith/logical.jl](src/chebfun/arith/logical.jl#L128) |
| `@chebfun/newDomain.m` | `newDomain` in [src/chebfun/core/domain.jl](src/chebfun/core/domain.jl#L74) |
| `@chebfun/nextpow2.m` | `nextpow2` in [src/chebfun/arith/misc.jl](src/chebfun/arith/misc.jl#L19) |
| `@chebfun/norm.m` | `norm` in [src/chebfun/calculus/norm.jl](src/chebfun/calculus/norm.jl#L22) |
| `@chebfun/normal.m` | `normal` in [src/chebfun/calculus/polys.jl](src/chebfun/calculus/polys.jl#L425) |
| `@chebfun/normest.m` | `normest` in [src/chebfun/calculus/norm.jl](src/chebfun/calculus/norm.jl#L131) |
| `@chebfun/not.m` | `!` in [src/chebfun/arith/logical.jl](src/chebfun/arith/logical.jl#L64)<br>`not` in [src/chebfun/arith/logical.jl](src/chebfun/arith/logical.jl#L51) |
| `@chebfun/nufft.m` | `chebfun_nufft` in [src/toplevel/nufft.jl](src/toplevel/nufft.jl#L16) |
| `@chebfun/nufft2.m` | `chebfun_nufft2` in [src/toplevel/nufft.jl](src/toplevel/nufft.jl#L420) |
| `@chebfun/null.m` | `null` in [src/chebfun/linalg/svd.jl](src/chebfun/linalg/svd.jl#L71) |
| `@chebfun/num2cell.m` | `num2cell` in [src/chebfun/struct/columns.jl](src/chebfun/struct/columns.jl#L292) |
| `@chebfun/numColumns.m` | `numColumns` in [src/chebfun/struct/queries.jl](src/chebfun/struct/queries.jl#L43) |
| `@chebfun/ode113.m` | `chebfun_ode113` in [src/chebfun/ode/odesolvers.jl](src/chebfun/ode/odesolvers.jl#L16) |
| `@chebfun/ode15s.m` | `chebfun_ode15s` in [src/chebfun/ode/odesolvers.jl](src/chebfun/ode/odesolvers.jl#L25) |
| `@chebfun/ode45.m` | `chebfun_ode45` in [src/chebfun/ode/odesolvers.jl](src/chebfun/ode/odesolvers.jl#L35) |
| `@chebfun/ode78.m` | `chebfun_ode78` in [src/chebfun/ode/odesolvers.jl](src/chebfun/ode/odesolvers.jl#L45). Solver **MISSING**. |
| `@chebfun/ode89.m` | `chebfun_ode89` in [src/chebfun/ode/odesolvers.jl](src/chebfun/ode/odesolvers.jl#L57). Solver **MISSING**. |
| `@chebfun/odesol.m` | `chebfun_odesol` in [src/chebfun/ode/odesolvers.jl](src/chebfun/ode/odesolvers.jl#L149) |
| `@chebfun/or.m` | `or` in [src/chebfun/arith/logical.jl](src/chebfun/arith/logical.jl#L18)<br>`|` in [src/chebfun/arith/logical.jl](src/chebfun/arith/logical.jl#L41) |
| `@chebfun/orth.m` | `orth` in [src/chebfun/linalg/svd.jl](src/chebfun/linalg/svd.jl#L103) |
| `@chebfun/overlap.m` | `overlap` in [src/chebfun/core/domain.jl](src/chebfun/core/domain.jl#L359) |
| `@chebfun/pchip.m` | `chebfun_pchip` in [src/chebfun/linalg/interp1.jl](src/chebfun/linalg/interp1.jl#L248) |
| `@chebfun/pde15s.m` | `pde15s` in [src/chebfun/ode/pdeSolve.jl](src/chebfun/ode/pdeSolve.jl#L106) |
| `@chebfun/pde23t.m` | `pde23t` in [src/chebfun/ode/pdeSolve.jl](src/chebfun/ode/pdeSolve.jl#L128) |
| `@chebfun/pdeSolve.m` | `pdeSolve` in [src/chebfun/ode/pdeSolve.jl](src/chebfun/ode/pdeSolve.jl#L150) |
| `@chebfun/permute.m` | `permute` in [src/chebfun/struct/transpose.jl](src/chebfun/struct/transpose.jl#L33) |
| `@chebfun/pinv.m` | `pinv` in [src/chebfun/linalg/svd.jl](src/chebfun/linalg/svd.jl#L134) |
| `@chebfun/plus.m` | `+` in [src/chebfun/arith/plus.jl](src/chebfun/arith/plus.jl#L112)<br>`plus` in [src/chebfun/arith/plus.jl](src/chebfun/arith/plus.jl#L12) |
| `@chebfun/poly.m` | `poly` in [src/chebfun/calculus/polys.jl](src/chebfun/calculus/polys.jl#L13) |
| `@chebfun/polyfit.m` | `polyfit` in [src/chebfun/calculus/polys.jl](src/chebfun/calculus/polys.jl#L75) |
| `@chebfun/polyfitL1.m` | `polyfitL1` in [src/chebfun/calculus/polys.jl](src/chebfun/calculus/polys.jl#L116) |
| `@chebfun/polyval.m` | `polyval` in [src/chebfun/calculus/polys.jl](src/chebfun/calculus/polys.jl#L44) |
| `@chebfun/pow2.m` | `pow2` in [src/chebfun/arith/power.jl](src/chebfun/arith/power.jl#L204) |
| `@chebfun/power.m` | `power` in [src/chebfun/arith/power.jl](src/chebfun/arith/power.jl#L11) |
| `@chebfun/prod.m` | `prod` in [src/chebfun/calculus/stats.jl](src/chebfun/calculus/stats.jl#L165) |
| `@chebfun/qr.m` | `qr` in [src/chebfun/linalg/qr.jl](src/chebfun/linalg/qr.jl#L18) |
| `@chebfun/quad.m` | `quad` in [src/chebfun/calculus/stats.jl](src/chebfun/calculus/stats.jl#L220) |
| `@chebfun/quantumstates.m` | `quantumstates` in [src/chebfun/ode/quantumstates.jl](src/chebfun/ode/quantumstates.jl#L22) |
| `@chebfun/quasi2cheb.m` | `quasi2cheb` in [src/chebfun/struct/columns.jl](src/chebfun/struct/columns.jl#L394) |
| `@chebfun/range.m` | `range` in [src/chebfun/calculus/polys.jl](src/chebfun/calculus/polys.jl#L225) |
| `@chebfun/rank.m` | `rank` in [src/chebfun/linalg/svd.jl](src/chebfun/linalg/svd.jl#L173) |
| `@chebfun/rdivide.m` | `rdivide` in [src/chebfun/arith/rdivide.jl](src/chebfun/arith/rdivide.jl#L11) |
| `@chebfun/real.m` | `real` in [src/chebfun/arith/complex.jl](src/chebfun/arith/complex.jl#L9) |
| `@chebfun/reallog.m` | `reallog` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L112) |
| `@chebfun/realpow.m` | `realpow` in [src/chebfun/arith/power.jl](src/chebfun/arith/power.jl#L171) |
| `@chebfun/realsqrt.m` | `realsqrt` in [src/chebfun/arith/power.jl](src/chebfun/arith/power.jl#L185) |
| `@chebfun/rem.m` | `rem` in [src/chebfun/arith/rounding.jl](src/chebfun/arith/rounding.jl#L98) |
| `@chebfun/remez.m` | `remez` in [src/chebfun/approx/remez.jl](src/chebfun/approx/remez.jl#L14) |
| `@chebfun/removeDeltas.m` | `removeDeltas` in [src/chebfun/struct/misc.jl](src/chebfun/struct/misc.jl#L23) |
| `@chebfun/repmat.m` | `repmat` in [src/chebfun/struct/columns.jl](src/chebfun/struct/columns.jl#L418) |
| `@chebfun/resetPointValues.m` | `resetPointValues` in [src/chebfun/core/breaks.jl](src/chebfun/core/breaks.jl#L120) |
| `@chebfun/residue.m` | `residue` in [src/chebfun/calculus/polys.jl](src/chebfun/calculus/polys.jl#L270) |
| `@chebfun/restrict.m` | `restrict` in [src/chebfun/core/domain.jl](src/chebfun/core/domain.jl#L252) |
| `@chebfun/roots.m` | `roots` in [src/chebfun/calculus/roots.jl](src/chebfun/calculus/roots.jl#L30) |
| `@chebfun/round.m` | `round` in [src/chebfun/arith/rounding.jl](src/chebfun/arith/rounding.jl#L79) |
| `@chebfun/sample.m` | `sample` in [src/chebfun/core/misc.jl](src/chebfun/core/misc.jl#L28) |
| `@chebfun/sec.m` | `sec` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/secd.m` | `secd` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/sech.m` | `sech` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/sign.m` | `sign` in [src/chebfun/arith/abs.jl](src/chebfun/arith/abs.jl#L36) |
| `@chebfun/simplify.m` | `simplify` in [src/chebfun/core/misc.jl](src/chebfun/core/misc.jl#L45) |
| `@chebfun/sin.m` | `sin` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/sinc.m` | `sinc` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L133) |
| `@chebfun/sind.m` | `sind` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/sinh.m` | `sinh` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/size.m` | `size` in [src/chebfun/struct/queries.jl](src/chebfun/struct/queries.jl#L91) |
| `@chebfun/spline.m` | `chebfun_spline` in [src/chebfun/linalg/interp1.jl](src/chebfun/linalg/interp1.jl#L185) |
| `@chebfun/sqrt.m` | `sqrt` in [src/chebfun/arith/power.jl](src/chebfun/arith/power.jl#L161) |
| `@chebfun/std.m` | `std` in [src/chebfun/calculus/stats.jl](src/chebfun/calculus/stats.jl#L70) |
| `@chebfun/subsasgn.m` | `setindex!` in [src/chebfun/core/subsref.jl](src/chebfun/core/subsref.jl#L272)<br>`subsasgn` in [src/chebfun/core/subsref.jl](src/chebfun/core/subsref.jl#L237) |
| `@chebfun/subspace.m` | `subspace` in [src/chebfun/linalg/svd.jl](src/chebfun/linalg/svd.jl#L222) |
| `@chebfun/subsref.m` | `getindex` in [src/chebfun/core/subsref.jl](src/chebfun/core/subsref.jl#L203)<br>`subsref` in [src/chebfun/core/subsref.jl](src/chebfun/core/subsref.jl#L34) |
| `@chebfun/sum.m` | `sum` in [src/chebfun/calculus/sum.jl](src/chebfun/calculus/sum.jl#L21) |
| `@chebfun/svd.m` | `svd` in [src/chebfun/linalg/svd.jl](src/chebfun/linalg/svd.jl#L27) |
| `@chebfun/tan.m` | `tan` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/tand.m` | `tand` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/tanh.m` | `tanh` in [src/chebfun/arith/elementary.jl](src/chebfun/arith/elementary.jl#L51) |
| `@chebfun/thresholdBreakpointValues.m` | `thresholdBreakpointValues` in [src/chebfun/core/breaks.jl](src/chebfun/core/breaks.jl#L104) |
| `@chebfun/times.m` | `*` in [src/chebfun/arith/times.jl](src/chebfun/arith/times.jl#L155)<br>`times` in [src/chebfun/arith/times.jl](src/chebfun/arith/times.jl#L10) |
| `@chebfun/tolUnion.m` | `chebfun_tolUnion` in [src/chebfun/core/breaks.jl](src/chebfun/core/breaks.jl#L134) |
| `@chebfun/tolUnique.m` | `chebfun_tolUnique` in [src/chebfun/core/breaks.jl](src/chebfun/core/breaks.jl#L153) |
| `@chebfun/transpose.m` | `transpose` in [src/chebfun/struct/transpose.jl](src/chebfun/struct/transpose.jl#L9) |
| `@chebfun/trigcoeffs.m` | `trigcoeffs` in [src/chebfun/calculus/coeffs.jl](src/chebfun/calculus/coeffs.jl#L129) |
| `@chebfun/trigpade.m` | `trigpade` in [src/chebfun/approx/trigpade.jl](src/chebfun/approx/trigpade.jl#L19) |
| `@chebfun/trigremez.m` | `trigremez` in [src/chebfun/approx/trigremez.jl](src/chebfun/approx/trigremez.jl#L23) |
| `@chebfun/truncate.m` | `truncate` in [src/chebfun/core/misc.jl](src/chebfun/core/misc.jl#L127) |
| `@chebfun/tweakDomain.m` | `tweakDomain` in [src/chebfun/core/domain.jl](src/chebfun/core/domain.jl#L118) |
| `@chebfun/uminus.m` | `-` in [src/chebfun/arith/plus.jl](src/chebfun/arith/plus.jl#L116)<br>`uminus` in [src/chebfun/arith/plus.jl](src/chebfun/arith/plus.jl#L95) |
| `@chebfun/unwrap.m` | `unwrap` in [src/chebfun/arith/complex.jl](src/chebfun/arith/complex.jl#L181) |
| `@chebfun/update.m` | `chebfun_update` in [src/chebfun/core/misc.jl](src/chebfun/core/misc.jl#L162) |
| `@chebfun/uplus.m` | `+` in [src/chebfun/arith/plus.jl](src/chebfun/arith/plus.jl#L112)<br>`uplus` in [src/chebfun/arith/plus.jl](src/chebfun/arith/plus.jl#L109) |
| `@chebfun/vander.m` | `vander` in [src/chebfun/linalg/vander.jl](src/chebfun/linalg/vander.jl#L10) |
| `@chebfun/var.m` | `var` in [src/chebfun/calculus/stats.jl](src/chebfun/calculus/stats.jl#L78) |
| `@chebfun/vertcat.m` | `_chebfun_vertcat` in [src/chebfun/core/cat.jl](src/chebfun/core/cat.jl#L122)<br>`vcat` in [src/chebfun/core/cat.jl](src/chebfun/core/cat.jl#L195)<br>`vertcat` in [src/chebfun/core/cat.jl](src/chebfun/core/cat.jl#L191) |
| `@chebfun/volt.m` | `volt` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L452) |
| `@chebfun/vscale.m` | `vscale` in [src/chebfun/struct/queries.jl](src/chebfun/struct/queries.jl#L171) |
| `@chebfun/whichInterval.m` | `chebfun_whichInterval` in [src/chebfun/core/breaks.jl](src/chebfun/core/breaks.jl#L172) |
| `@chebfun/why.m` | `why` in [src/chebfun/struct/misc.jl](src/chebfun/struct/misc.jl#L225) |
| `@chebfun/xor.m` | `xor` in [src/chebfun/arith/logical.jl](src/chebfun/arith/logical.jl#L71) |

### @chebfun2

| MATLAB source | Julia counterpart |
| --- | --- |
| `@chebfun2/abs.m` | `abs` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L566) (inherited) |
| `@chebfun2/biharm.m` | `biharm` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L300) (inherited) |
| `@chebfun2/biharmonic.m` | `biharmonic` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L296) (inherited) |
| `@chebfun2/cdr.m` | `cdr` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L145) (inherited) |
| `@chebfun2/chebcoeffs2.m` | `chebcoeffs2` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L71) (inherited) |
| `@chebfun2/chebfun2.m` | `ChebFun2` in [src/chebfun2/constructor.jl](src/chebfun2/constructor.jl#L50)<br>`ChebFun2` in [src/chebfun2/types.jl](src/chebfun2/types.jl#L39)<br>`chebfun2` in [src/chebfun2/constructor.jl](src/chebfun2/constructor.jl#L30) |
| `@chebfun2/chebpolyval2.m` | `chebpolyval2` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L180) |
| `@chebfun2/chebpts2.m` | `chebfun2_chebpts2` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L34) |
| `@chebfun2/chol.m` | `chol` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L192) (inherited) |
| `@chebfun2/coeffs2.m` | `coeffs2` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L109) |
| `@chebfun2/coeffs2vals.m` | `chebfun2_coeffs2vals` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L213) |
| `@chebfun2/complex.m` | `complex` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L637) (inherited) |
| `@chebfun2/compose.m` | `compose` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L38)<br>`compose` in [src/chebfun2/compose_chebfun.jl](src/chebfun2/compose_chebfun.jl#L15) |
| `@chebfun2/conj.m` | `conj` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@chebfun2/constructor.m` | `_chebfun2_constructor` in [src/chebfun2/constructor.jl](src/chebfun2/constructor.jl#L56) |
| `@chebfun2/cos.m` | `cos` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@chebfun2/cosh.m` | `cosh` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@chebfun2/ctranspose.m` | `adjoint` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L712) (inherited)<br>`ctranspose` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L711) (inherited) |
| `@chebfun2/cumprod.m` | `cumprod` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L204) (inherited) |
| `@chebfun2/cumsum.m` | `cumsum` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L167) (inherited) |
| `@chebfun2/cumsum2.m` | `cumsum2` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L189) (inherited) |
| `@chebfun2/dblquad.m` | `dblquad` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L159) (inherited) |
| `@chebfun2/diag.m` | `diag` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L399) (inherited) |
| `@chebfun2/diff.m` | `diff` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L229) (inherited) |
| `@chebfun2/diffx.m` | `diffx` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L310) |
| `@chebfun2/diffy.m` | `diffy` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L318) |
| `@chebfun2/discriminant.m` | `discriminant` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L327) |
| `@chebfun2/disp.m` | `show` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L797) |
| `@chebfun2/display.m` | `show` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L797) |
| `@chebfun2/domainCheck.m` | `domainCheck` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L51) (inherited) |
| `@chebfun2/domainarea.m` | `domainarea` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L67) (inherited) |
| `@chebfun2/eig.m` | `eig` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L384) |
| `@chebfun2/ellipsoid.m` | `ellipsoid` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L661) |
| `@chebfun2/exp.m` | `exp` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@chebfun2/feval.m` | `feval` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L192) (inherited) |
| `@chebfun2/fevalm.m` | `fevalm` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L335) (inherited) |
| `@chebfun2/flipdim.m` | `flipdim` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L404) (inherited) |
| `@chebfun2/fliplr.m` | `fliplr` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L376) (inherited) |
| `@chebfun2/flipud.m` | `flipud` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L390) (inherited) |
| `@chebfun2/fred.m` | `fred` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L425) |
| `@chebfun2/get.m` | `get` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L490) |
| `@chebfun2/grad.m` | `grad` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L277) (inherited) |
| `@chebfun2/gradient.m` | `gradient` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L261) (inherited) |
| `@chebfun2/horzcat.m` | `hcat` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L735) (inherited)<br>`horzcat` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L732) (inherited) |
| `@chebfun2/imag.m` | `imag` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@chebfun2/integral.m` | `integral` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L121) (inherited) |
| `@chebfun2/integral2.m` | `integral2` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L56) (inherited) |
| `@chebfun2/isPeriodicTech.m` | `isPeriodicTech` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L301) |
| `@chebfun2/isempty.m` | `isempty` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L11) (inherited) |
| `@chebfun2/isequal.m` | `isequal` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L88) (inherited) |
| `@chebfun2/isreal.m` | `isreal` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L78) (inherited) |
| `@chebfun2/iszero.m` | `iszero` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L102) (inherited) |
| `@chebfun2/jacobian.m` | `jacobian` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L366) |
| `@chebfun2/lap.m` | `lap` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L288) (inherited) |
| `@chebfun2/laplacian.m` | `laplacian` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L285) (inherited) |
| `@chebfun2/ldivide.m` | `ldivide` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L462) (inherited) |
| `@chebfun2/length.m` | `length` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L20) (inherited) |
| `@chebfun2/log.m` | `log` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L605) (inherited) |
| `@chebfun2/lu.m` | `lu` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L140) (inherited) |
| `@chebfun2/max.m` | `max` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L473) (inherited)<br>`maximum` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L505) (inherited) |
| `@chebfun2/max2.m` | `max2` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L534) (inherited) |
| `@chebfun2/mean.m` | `mean` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L309) (inherited) |
| `@chebfun2/mean2.m` | `mean2` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L329) (inherited) |
| `@chebfun2/median.m` | `median` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L379) (inherited) |
| `@chebfun2/min.m` | `min` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L514) (inherited)<br>`minimum` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L525) (inherited) |
| `@chebfun2/min2.m` | `min2` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L549) (inherited) |
| `@chebfun2/minandmax2.m` | `minandmax2` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L589) (inherited) |
| `@chebfun2/minandmax2est.m` | `minandmax2est` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L563) (inherited) |
| `@chebfun2/minus.m` | `minus` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L271) (inherited)<br>`-` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L278) (inherited) |
| `@chebfun2/mldivide.m` | `mldivide` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L491) (inherited)<br>`\` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L512) (inherited) |
| `@chebfun2/mrdivide.m` | `mrdivide` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L472) (inherited)<br>`/` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L482) (inherited) |
| `@chebfun2/mtimes.m` | `mtimes` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L333) (inherited)<br>`*` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L409) (inherited) |
| `@chebfun2/norm.m` | `norm` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L268) (inherited) |
| `@chebfun2/normalizePivots.m` | `normalizePivots` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L779) (inherited) |
| `@chebfun2/normalizeRowsAndCols.m` | `normalizeRowsAndCols` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L754) (inherited) |
| `@chebfun2/outerProduct.m` | `chebfun2_outerProduct` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L484) |
| `@chebfun2/paduaVals2coeffs.m` | `chebfun2_paduaVals2coeffs` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L522) |
| `@chebfun2/pivots.m` | `pivots` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L668) (inherited) |
| `@chebfun2/plus.m` | `plus` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L158) (inherited)<br>`+` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L275) (inherited) |
| `@chebfun2/poisson.m` | `chebfun2_poisson` in [src/chebfun2/poisson.jl](src/chebfun2/poisson.jl#L23) |
| `@chebfun2/pol2cart.m` | `pol2cart` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L606) |
| `@chebfun2/poldec.m` | `poldec` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L410) |
| `@chebfun2/potential.m` | `potential` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L682) |
| `@chebfun2/power.m` | `power` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L550) (inherited) |
| `@chebfun2/prod.m` | `prod` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L213) (inherited) |
| `@chebfun2/qr.m` | `qr` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L100) (inherited) |
| `@chebfun2/quad2d.m` | `quad2d` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L142) (inherited) |
| `@chebfun2/rank.m` | `rank` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L76) (inherited) |
| `@chebfun2/rdivide.m` | `rdivide` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L452) (inherited) |
| `@chebfun2/real.m` | `real` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@chebfun2/restrict.m` | `restrict` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L330) (inherited) |
| `@chebfun2/roots.m` | `roots` in [src/chebfun2/roots.jl](src/chebfun2/roots.jl#L21) (inherited) |
| `@chebfun2/sample.m` | `sample` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L271) |
| `@chebfun2/sampleTest.m` | `sampleTest` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L586) (inherited) |
| `@chebfun2/simplify.m` | `simplify` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L540) (inherited) |
| `@chebfun2/sin.m` | `sin` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@chebfun2/singleSignTest.m` | `singleSignTest` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L644) (inherited) |
| `@chebfun2/sinh.m` | `sinh` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@chebfun2/size.m` | `size` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L39) (inherited) |
| `@chebfun2/sph2cart.m` | `sph2cart` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L621) |
| `@chebfun2/sphere.m` | `sphere` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L637) |
| `@chebfun2/sqrt.m` | `sqrt` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L585) (inherited) |
| `@chebfun2/squeeze.m` | `squeeze` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L426) (inherited) |
| `@chebfun2/std.m` | `std` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L352) (inherited) |
| `@chebfun2/std2.m` | `std2` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L341) (inherited) |
| `@chebfun2/subsref.m` | `getindex` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L481) (inherited)<br>`subsref` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L422) (inherited) |
| `@chebfun2/sum.m` | `sum` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L15) (inherited) |
| `@chebfun2/sum2.m` | `sum2` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L111) (inherited) |
| `@chebfun2/sumdisk.m` | `sumdisk` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L707) |
| `@chebfun2/surfacearea.m` | `surfacearea` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L429) (inherited) |
| `@chebfun2/svd.m` | `svd` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L15) (inherited) |
| `@chebfun2/tan.m` | `tan` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@chebfun2/tand.m` | `tand` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@chebfun2/tanh.m` | `tanh` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@chebfun2/times.m` | `times` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L289) (inherited) |
| `@chebfun2/trace.m` | `trace` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L418) (inherited) |
| `@chebfun2/transpose.m` | `transpose` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L693) (inherited) |
| `@chebfun2/uminus.m` | `uminus` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L715) (inherited)<br>`-` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L720) (inherited) |
| `@chebfun2/uplus.m` | `uplus` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L723) (inherited)<br>`+` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L724) (inherited) |
| `@chebfun2/vals2coeffs.m` | `chebfun2_vals2coeffs` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L237) |
| `@chebfun2/vertcat.m` | `vertcat` in [src/chebfun2/chebfun2v.jl](src/chebfun2/chebfun2v.jl#L126) (inherited)<br>`vcat` in [src/chebfun2/chebfun2v.jl](src/chebfun2/chebfun2v.jl#L153) (inherited) |
| `@chebfun2/volt.m` | `volt` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L452) |
| `@chebfun2/vscale.m` | `vscale` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L514) (inherited) |

### @chebfun2v

| MATLAB source | Julia counterpart |
| --- | --- |
| `@chebfun2v/chebfun2v.m` | `ChebFun2v` in [src/chebfun2/types.jl](src/chebfun2/types.jl#L86)<br>`chebfun2v` in [src/chebfun2/chebfun2v.jl](src/chebfun2/chebfun2v.jl#L21) |
| `@chebfun2v/coeffs2.m` | `coeffs2` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L57) |
| `@chebfun2v/coeffs2chebfun2v.m` | `chebfun2v_coeffs2chebfun2v` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L100) |
| `@chebfun2v/coeffs2vals.m` | `chebfun2v_coeffs2vals` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L76) |
| `@chebfun2v/compose.m` | `compose` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L119)<br>`compose` in [src/chebfun2/compose_chebfun.jl](src/chebfun2/compose_chebfun.jl#L43) |
| `@chebfun2v/conj.m` | `conj` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L218) |
| `@chebfun2v/cross.m` | `cross` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L698) |
| `@chebfun2v/ctranspose.m` | `adjoint` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L285)<br>`ctranspose` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L281) |
| `@chebfun2v/curl.m` | `curl` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L752) |
| `@chebfun2v/diff.m` | `diff` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L770) |
| `@chebfun2v/diffx.m` | `diffx` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L785) |
| `@chebfun2v/diffy.m` | `diffy` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L788) |
| `@chebfun2v/disp.m` | `show` in [src/chebfun2/chebfun2v.jl](src/chebfun2/chebfun2v.jl#L170) |
| `@chebfun2v/display.m` | `show` in [src/chebfun2/chebfun2v.jl](src/chebfun2/chebfun2v.jl#L170) |
| `@chebfun2v/div.m` | `div` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L809) |
| `@chebfun2v/divergence.m` | `divergence` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L796) |
| `@chebfun2v/divgrad.m` | `divgrad` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L817) |
| `@chebfun2v/dot.m` | `dot` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L723) |
| `@chebfun2v/feval.m` | `feval` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L958) |
| `@chebfun2v/get.m` | `get` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L974) |
| `@chebfun2v/horzcat.m` | `hcat` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L1110)<br>`horzcat` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L1109) |
| `@chebfun2v/imag.m` | `imag` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L239) |
| `@chebfun2v/integral.m` | `integral` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L911) |
| `@chebfun2v/isPeriodicTech.m` | `isPeriodicTech` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L261) |
| `@chebfun2v/isempty.m` | `isempty` in [src/chebfun2/chebfun2v.jl](src/chebfun2/chebfun2v.jl#L160) |
| `@chebfun2v/isreal.m` | `isreal` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L250) |
| `@chebfun2v/jacobian.m` | `jacobian` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L833) |
| `@chebfun2v/laplacian.m` | `laplacian` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L852) |
| `@chebfun2v/ldivide.m` | `ldivide` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L588) |
| `@chebfun2v/minandmax2est.m` | `minandmax2est` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L938) |
| `@chebfun2v/minus.m` | `-` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L365)<br>`minus` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L358) |
| `@chebfun2v/mldivide.m` | `\` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L644)<br>`mldivide` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L610) |
| `@chebfun2v/mrdivide.m` | `/` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L642)<br>`mrdivide` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L639) |
| `@chebfun2v/mtimes.m` | `*` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L410)<br>`*` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L498)<br>`mtimes` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L494) |
| `@chebfun2v/norm.m` | `norm` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L893) |
| `@chebfun2v/normal.m` | `normal` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L866) |
| `@chebfun2v/ode45.m` | `ode45` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L1167) |
| `@chebfun2v/plus.m` | `+` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L362)<br>`plus` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L309) |
| `@chebfun2v/power.m` | `power` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L686) |
| `@chebfun2v/rdivide.m` | `rdivide` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L543) |
| `@chebfun2v/real.m` | `real` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L228) |
| `@chebfun2v/roots.m` | `roots` in [src/chebfun2/chebfun2v_roots.jl](src/chebfun2/chebfun2v_roots.jl#L22) |
| `@chebfun2v/size.m` | `size` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L995) |
| `@chebfun2v/subsref.m` | `getindex` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L1079)<br>`subsref` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L1087) |
| `@chebfun2v/times.m` | `*` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L410)<br>`*` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L498)<br>`times` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L377) |
| `@chebfun2v/transpose.m` | `transpose` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L270) |
| `@chebfun2v/uminus.m` | `-` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L365)<br>`uminus` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L292) |
| `@chebfun2v/uplus.m` | `+` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L362)<br>`uplus` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L298) |
| `@chebfun2v/vals2coeffs.m` | `chebfun2v_vals2coeffs` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L88) |
| `@chebfun2v/vertcat.m` | `vcat` in [src/chebfun2/chebfun2v.jl](src/chebfun2/chebfun2v.jl#L153)<br>`vcat` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L1150)<br>`vertcat` in [src/chebfun2/chebfun2v.jl](src/chebfun2/chebfun2v.jl#L126)<br>`vertcat` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L1148) |
| `@chebfun2v/vscale.m` | `vscale` in [src/chebfun2/chebfun2v_methods.jl](src/chebfun2/chebfun2v_methods.jl#L44) |

### @chebfun3

| MATLAB source | Julia counterpart |
| --- | --- |
| `@chebfun3/abs.m` | `abs` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L409) |
| `@chebfun3/biharm.m` | `biharm` in [src/chebfun3/calculus.jl](src/chebfun3/calculus.jl#L512) |
| `@chebfun3/biharmonic.m` | `biharmonic` in [src/chebfun3/calculus.jl](src/chebfun3/calculus.jl#L488) |
| `@chebfun3/chebcoeffs3.m` | `chebcoeffs3` in [src/chebfun3/misc.jl](src/chebfun3/misc.jl#L157) |
| `@chebfun3/chebfun3.m` | `ChebFun3` in [src/chebfun3/types.jl](src/chebfun3/types.jl#L30)<br>`chebfun3` in [src/chebfun3/constructor.jl](src/chebfun3/constructor.jl#L121) |
| `@chebfun3/chebfun3classic.m` | `_chebfun3_chebfun3classic` in [src/chebfun3/constructor.jl](src/chebfun3/constructor.jl#L1204) |
| `@chebfun3/chebfun3double.m` | `_chebfun3_chebfun3double` in [src/chebfun3/constructor.jl](src/chebfun3/constructor.jl#L834) |
| `@chebfun3/chebfun3f.m` | `_chebfun3_chebfun3f` in [src/chebfun3/constructor.jl](src/chebfun3/constructor.jl#L354) |
| `@chebfun3/chebpolyval3.m` | `chebpolyval3` in [src/chebfun3/feval.jl](src/chebfun3/feval.jl#L241) |
| `@chebfun3/coeffs2vals.m` | `coeffs2vals` in [src/chebfun3/static.jl](src/chebfun3/static.jl#L227) |
| `@chebfun3/coeffs3.m` | `coeffs3` in [src/chebfun3/misc.jl](src/chebfun3/misc.jl#L184) |
| `@chebfun3/complex.m` | `complex` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L480) |
| `@chebfun3/compose.m` | `compose` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L291) |
| `@chebfun3/conj.m` | `conj` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L473) |
| `@chebfun3/constructor.m` | `_chebfun3_constructor` in [src/chebfun3/constructor.jl](src/chebfun3/constructor.jl#L133) |
| `@chebfun3/cos.m` | `cos` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L460) |
| `@chebfun3/cosh.m` | `cosh` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L460) |
| `@chebfun3/cumsum.m` | `cumsum` in [src/chebfun3/calculus.jl](src/chebfun3/calculus.jl#L171) |
| `@chebfun3/cumsum2.m` | `cumsum2` in [src/chebfun3/calculus.jl](src/chebfun3/calculus.jl#L191) |
| `@chebfun3/cumsum3.m` | `cumsum3` in [src/chebfun3/calculus.jl](src/chebfun3/calculus.jl#L214) |
| `@chebfun3/diff.m` | `diff` in [src/chebfun3/calculus.jl](src/chebfun3/calculus.jl#L233) |
| `@chebfun3/diffx.m` | `diffx` in [src/chebfun3/calculus.jl](src/chebfun3/calculus.jl#L275) |
| `@chebfun3/diffy.m` | `diffy` in [src/chebfun3/calculus.jl](src/chebfun3/calculus.jl#L277) |
| `@chebfun3/diffz.m` | `diffz` in [src/chebfun3/calculus.jl](src/chebfun3/calculus.jl#L279) |
| `@chebfun3/discreteHOSVD.m` | `chebfun3_discreteHOSVD` in [src/chebfun3/static.jl](src/chebfun3/static.jl#L267) |
| `@chebfun3/disp.m` | `disp` in [src/chebfun3/feval.jl](src/chebfun3/feval.jl#L716)<br>`show` in [src/chebfun3/feval.jl](src/chebfun3/feval.jl#L684) |
| `@chebfun3/display.m` | `show` in [src/chebfun3/feval.jl](src/chebfun3/feval.jl#L684) |
| `@chebfun3/domainCheck.m` | `domainCheck` in [src/chebfun3/feval.jl](src/chebfun3/feval.jl#L535) |
| `@chebfun3/domainvolume.m` | `domainvolume` in [src/chebfun3/feval.jl](src/chebfun3/feval.jl#L551) |
| `@chebfun3/exp.m` | `exp` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L460) |
| `@chebfun3/feval.m` | `feval` in [src/chebfun3/feval.jl](src/chebfun3/feval.jl#L35) |
| `@chebfun3/fevalt.m` | `fevalt` in [src/chebfun3/feval.jl](src/chebfun3/feval.jl#L223) |
| `@chebfun3/fold.m` | `fold` in [src/chebfun3/static.jl](src/chebfun3/static.jl#L185) |
| `@chebfun3/get.m` | `get` in [src/chebfun3/feval.jl](src/chebfun3/feval.jl#L342) |
| `@chebfun3/grad.m` | `grad` in [src/chebfun3/calculus.jl](src/chebfun3/calculus.jl#L422) |
| `@chebfun3/gradient.m` | `gradient` in [src/chebfun3/calculus.jl](src/chebfun3/calculus.jl#L415) |
| `@chebfun3/hosvd.m` | `hosvd` in [src/chebfun3/misc.jl](src/chebfun3/misc.jl#L15) |
| `@chebfun3/imag.m` | `imag` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L471) |
| `@chebfun3/integral.m` | `integral` in [src/chebfun3/calculus.jl](src/chebfun3/calculus.jl#L96) |
| `@chebfun3/integral2.m` | `integral2` in [src/chebfun3/calculus.jl](src/chebfun3/calculus.jl#L120) |
| `@chebfun3/integral3.m` | `integral3` in [src/chebfun3/calculus.jl](src/chebfun3/calculus.jl#L153) |
| `@chebfun3/isPeriodicTech.m` | `isPeriodicTech` in [src/chebfun3/feval.jl](src/chebfun3/feval.jl#L527) |
| `@chebfun3/isempty.m` | `isempty` in [src/chebfun3/feval.jl](src/chebfun3/feval.jl#L467) |
| `@chebfun3/isequal.m` | `isequal` in [src/chebfun3/feval.jl](src/chebfun3/feval.jl#L511) |
| `@chebfun3/isreal.m` | `isreal` in [src/chebfun3/feval.jl](src/chebfun3/feval.jl#L500) |
| `@chebfun3/iszero.m` | `iszero` in [src/chebfun3/feval.jl](src/chebfun3/feval.jl#L474) |
| `@chebfun3/jacobian.m` | `jacobian` in [src/chebfun3/calculus.jl](src/chebfun3/calculus.jl#L451) |
| `@chebfun3/lap.m` | `lap` in [src/chebfun3/calculus.jl](src/chebfun3/calculus.jl#L481) |
| `@chebfun3/laplacian.m` | `laplacian` in [src/chebfun3/calculus.jl](src/chebfun3/calculus.jl#L461) |
| `@chebfun3/ldivide.m` | `ldivide` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L221) |
| `@chebfun3/length.m` | `length` in [src/chebfun3/feval.jl](src/chebfun3/feval.jl#L399) |
| `@chebfun3/log.m` | `log` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L444) |
| `@chebfun3/max.m` | `max` in [src/chebfun3/misc.jl](src/chebfun3/misc.jl#L226)<br>`maximum` in [src/chebfun3/misc.jl](src/chebfun3/misc.jl#L238) |
| `@chebfun3/max2.m` | `max2` in [src/chebfun3/misc.jl](src/chebfun3/misc.jl#L281) |
| `@chebfun3/max3.m` | `max3` in [src/chebfun3/misc.jl](src/chebfun3/misc.jl#L327) |
| `@chebfun3/mean.m` | `mean` in [src/chebfun3/calculus.jl](src/chebfun3/calculus.jl#L287) |
| `@chebfun3/mean2.m` | `mean2` in [src/chebfun3/calculus.jl](src/chebfun3/calculus.jl#L306) |
| `@chebfun3/mean3.m` | `mean3` in [src/chebfun3/calculus.jl](src/chebfun3/calculus.jl#L329) |
| `@chebfun3/min.m` | `min` in [src/chebfun3/misc.jl](src/chebfun3/misc.jl#L235)<br>`minimum` in [src/chebfun3/misc.jl](src/chebfun3/misc.jl#L239) |
| `@chebfun3/min2.m` | `min2` in [src/chebfun3/misc.jl](src/chebfun3/misc.jl#L288) |
| `@chebfun3/min3.m` | `min3` in [src/chebfun3/misc.jl](src/chebfun3/misc.jl#L342) |
| `@chebfun3/minandmax3.m` | `minandmax3` in [src/chebfun3/misc.jl](src/chebfun3/misc.jl#L359) |
| `@chebfun3/minandmax3est.m` | `minandmax3est` in [src/chebfun3/misc.jl](src/chebfun3/misc.jl#L608) |
| `@chebfun3/minus.m` | `minus` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L67)<br>`-` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L491) |
| `@chebfun3/mldivide.m` | `mldivide` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L229)<br>`\` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L497) |
| `@chebfun3/mrdivide.m` | `/` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L496)<br>`mrdivide` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L208) |
| `@chebfun3/mtimes.m` | `mtimes` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L118)<br>`*` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L494) |
| `@chebfun3/myind2sub.m` | `chebfun3_myind2sub` in [src/chebfun3/static.jl](src/chebfun3/static.jl#L254) |
| `@chebfun3/ndf.m` | `ndf` in [src/chebfun3/feval.jl](src/chebfun3/feval.jl#L563) |
| `@chebfun3/norm.m` | `norm` in [src/chebfun3/misc.jl](src/chebfun3/misc.jl#L625) |
| `@chebfun3/normal.m` | `normal` in [src/chebfun3/calculus.jl](src/chebfun3/calculus.jl#L431) |
| `@chebfun3/outerProd.m` | `chebfun3_outerProd` in [src/chebfun3/static.jl](src/chebfun3/static.jl#L105) |
| `@chebfun3/permute.m` | `permute` in [src/chebfun3/feval.jl](src/chebfun3/feval.jl#L577) |
| `@chebfun3/plus.m` | `plus` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L17)<br>`+` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L488) |
| `@chebfun3/power.m` | `power` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L248) |
| `@chebfun3/private/sampleTest.m` | `_chebfun3_sampleTest` in [src/chebfun3/constructor.jl](src/chebfun3/constructor.jl#L1639) |
| `@chebfun3/private/singleSignTest.m` | `_chebfun3_singleSignTest` in [src/chebfun3/constructor.jl](src/chebfun3/constructor.jl#L1697) |
| `@chebfun3/rank.m` | `rank` in [src/chebfun3/feval.jl](src/chebfun3/feval.jl#L382) |
| `@chebfun3/rdivide.m` | `rdivide` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L177) |
| `@chebfun3/real.m` | `real` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L469) |
| `@chebfun3/restrict.m` | `restrict` in [src/chebfun3/misc.jl](src/chebfun3/misc.jl#L94) |
| `@chebfun3/root.m` | `root` in [src/chebfun3/misc.jl](src/chebfun3/misc.jl#L671) |
| `@chebfun3/sample.m` | `sample` in [src/chebfun3/feval.jl](src/chebfun3/feval.jl#L270) |
| `@chebfun3/simplify.m` | `simplify` in [src/chebfun3/misc.jl](src/chebfun3/misc.jl#L54) |
| `@chebfun3/sin.m` | `sin` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L460) |
| `@chebfun3/sinh.m` | `sinh` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L460) |
| `@chebfun3/size.m` | `size` in [src/chebfun3/feval.jl](src/chebfun3/feval.jl#L420) |
| `@chebfun3/sqrt.m` | `sqrt` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L427) |
| `@chebfun3/squeeze.m` | `squeeze` in [src/chebfun3/feval.jl](src/chebfun3/feval.jl#L614) |
| `@chebfun3/std.m` | `std` in [src/chebfun3/calculus.jl](src/chebfun3/calculus.jl#L342) |
| `@chebfun3/std2.m` | `std2` in [src/chebfun3/calculus.jl](src/chebfun3/calculus.jl#L374) |
| `@chebfun3/std3.m` | `std3` in [src/chebfun3/calculus.jl](src/chebfun3/calculus.jl#L403) |
| `@chebfun3/subsref.m` | `subsref` in [src/chebfun3/feval.jl](src/chebfun3/feval.jl#L299) |
| `@chebfun3/sum.m` | `sum` in [src/chebfun3/calculus.jl](src/chebfun3/calculus.jl#L21) |
| `@chebfun3/sum2.m` | `sum2` in [src/chebfun3/calculus.jl](src/chebfun3/calculus.jl#L54) |
| `@chebfun3/sum3.m` | `sum3` in [src/chebfun3/calculus.jl](src/chebfun3/calculus.jl#L79) |
| `@chebfun3/tan.m` | `tan` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L460) |
| `@chebfun3/tand.m` | `tand` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L460) |
| `@chebfun3/tanh.m` | `tanh` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L460) |
| `@chebfun3/times.m` | `times` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L93) |
| `@chebfun3/tucker.m` | `tucker` in [src/chebfun3/feval.jl](src/chebfun3/feval.jl#L366) |
| `@chebfun3/txm.m` | `txm` in [src/chebfun3/static.jl](src/chebfun3/static.jl#L122) |
| `@chebfun3/uminus.m` | `uminus` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L76)<br>`-` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L493) |
| `@chebfun3/unfold.m` | `unfold` in [src/chebfun3/static.jl](src/chebfun3/static.jl#L162) |
| `@chebfun3/uplus.m` | `uplus` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L84)<br>`+` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L490) |
| `@chebfun3/vals2coeffs.m` | `vals2coeffs` in [src/chebfun3/static.jl](src/chebfun3/static.jl#L208) |
| `@chebfun3/vertcat.m` | `vcat` in [src/chebfun3/feval.jl](src/chebfun3/feval.jl#L658)<br>`vertcat` in [src/chebfun3/feval.jl](src/chebfun3/feval.jl#L681) |
| `@chebfun3/vscale.m` | `vscale` in [src/chebfun3/feval.jl](src/chebfun3/feval.jl#L435) |

### @chebfun3t

| MATLAB source | Julia counterpart |
| --- | --- |
| `@chebfun3t/chebfun3t.m` | `ChebFun3t` in [src/chebfun3/types.jl](src/chebfun3/types.jl#L61)<br>`chebfun3t` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L27) |
| `@chebfun3t/coeffs2vals.m` | `coeffs2vals` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L14) |
| `@chebfun3t/constructor.m` | `_chebfun3t_constructor` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L34) |
| `@chebfun3t/cos.m` | `cos` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L605) |
| `@chebfun3t/cosh.m` | `cosh` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L605) |
| `@chebfun3t/display.m` | `show` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L458) |
| `@chebfun3t/domainCheck.m` | `domainCheck` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L370) |
| `@chebfun3t/exp.m` | `exp` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L605) |
| `@chebfun3t/feval.m` | `feval` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L271) |
| `@chebfun3t/fold.m` | `fold` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L8) |
| `@chebfun3t/get.m` | `get` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L339) |
| `@chebfun3t/isempty.m` | `isempty` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L349) |
| `@chebfun3t/ldivide.m` | `ldivide` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L571) |
| `@chebfun3t/length.m` | `length` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L357) |
| `@chebfun3t/minus.m` | `-` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L615)<br>`minus` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L521) |
| `@chebfun3t/mldivide.m` | `\` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L621)<br>`mldivide` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L576) |
| `@chebfun3t/mtimes.m` | `*` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L618)<br>`mtimes` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L538) |
| `@chebfun3t/ndf.m` | `ndf` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L367) |
| `@chebfun3t/norm.m` | `norm` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L427) |
| `@chebfun3t/plus.m` | `+` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L613)<br>`plus` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L484) |
| `@chebfun3t/power.m` | `power` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L583) |
| `@chebfun3t/rdivide.m` | `rdivide` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L550) |
| `@chebfun3t/sampleTest.m` | `sampleTest` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L255) |
| `@chebfun3t/sin.m` | `sin` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L605) |
| `@chebfun3t/sinh.m` | `sinh` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L605) |
| `@chebfun3t/subsref.m` | `subsref` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L329) |
| `@chebfun3t/sum3.m` | `sum3` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L402) |
| `@chebfun3t/tan.m` | `tan` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L605) |
| `@chebfun3t/tand.m` | `tand` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L605) |
| `@chebfun3t/tanh.m` | `tanh` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L605) |
| `@chebfun3t/times.m` | `*` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L618)<br>`times` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L527) |
| `@chebfun3t/txm.m` | `txm` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L10) |
| `@chebfun3t/uminus.m` | `-` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L615)<br>`uminus` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L515) |
| `@chebfun3t/unfold.m` | `unfold` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L6) |
| `@chebfun3t/vals2coeffs.m` | `vals2coeffs` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L12) |
| `@chebfun3t/vertscale.m` | `vertscale` in [src/chebfun3/chebfun3t.jl](src/chebfun3/chebfun3t.jl#L381) |

### @chebfun3v

| MATLAB source | Julia counterpart |
| --- | --- |
| `@chebfun3v/chebfun3v.m` | `ChebFun3v` in [src/chebfun3/types.jl](src/chebfun3/types.jl#L45)<br>`chebfun3v` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L14) |
| `@chebfun3v/compose.m` | `compose` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L382)<br>`compose` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L860) |
| `@chebfun3v/conj.m` | `conj` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L296) |
| `@chebfun3v/cross.m` | `cross` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L625) |
| `@chebfun3v/ctranspose.m` | `adjoint` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L292) |
| `@chebfun3v/curl.m` | `curl` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L642) |
| `@chebfun3v/diff.m` | `diff` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L604) |
| `@chebfun3v/diffx.m` | `diffx` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L614) |
| `@chebfun3v/diffy.m` | `diffy` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L616) |
| `@chebfun3v/diffz.m` | `diffz` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L618) |
| `@chebfun3v/disp.m` | `disp` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L240)<br>`show` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L226) |
| `@chebfun3v/display.m` | `show` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L226) |
| `@chebfun3v/div.m` | `div` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L685) |
| `@chebfun3v/divergence.m` | `divergence` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L659) |
| `@chebfun3v/divgrad.m` | `divgrad` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L692) |
| `@chebfun3v/dot.m` | `dot` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L706) |
| `@chebfun3v/feval.m` | `feval` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L154) |
| `@chebfun3v/get.m` | `get` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L95) |
| `@chebfun3v/horzcat.m` | `hcat` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L244) |
| `@chebfun3v/imag.m` | `imag` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L296) |
| `@chebfun3v/integral.m` | `integral` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L776) |
| `@chebfun3v/integral2.m` | `integral2` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L803) |
| `@chebfun3v/isPeriodicTech.m` | `isPeriodicTech` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L104) |
| `@chebfun3v/isempty.m` | `isempty` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L92) |
| `@chebfun3v/isreal.m` | `isreal` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L107) |
| `@chebfun3v/jacobian.m` | `jacobian` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L742) |
| `@chebfun3v/lap.m` | `lap` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L734) |
| `@chebfun3v/laplacian.m` | `laplacian` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L727) |
| `@chebfun3v/ldivide.m` | `ldivide` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L491) |
| `@chebfun3v/minandmax3est.m` | `minandmax3est` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L137) |
| `@chebfun3v/minus.m` | `-` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L586)<br>`minus` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L353) |
| `@chebfun3v/mldivide.m` | `\` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L593)<br>`mldivide` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L543) |
| `@chebfun3v/mrdivide.m` | `/` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L592)<br>`mrdivide` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L521) |
| `@chebfun3v/mtimes.m` | `*` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L494)<br>`*` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L589)<br>`mtimes` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L144)<br>`mtimes` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L397) |
| `@chebfun3v/norm.m` | `norm` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L761) |
| `@chebfun3v/plus.m` | `+` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L583)<br>`plus` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L319) |
| `@chebfun3v/power.m` | `power` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L565) |
| `@chebfun3v/rdivide.m` | `rdivide` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L464) |
| `@chebfun3v/real.m` | `real` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L296) |
| `@chebfun3v/root.m` | `root` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L833) |
| `@chebfun3v/roots.m` | `roots` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L846) |
| `@chebfun3v/size.m` | `size` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L115) |
| `@chebfun3v/subsref.m` | `getindex` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L223)<br>`subsref` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L185) |
| `@chebfun3v/times.m` | `*` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L494)<br>`*` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L589)<br>`times` in [src/chebfun3/arith.jl](src/chebfun3/arith.jl#L102)<br>`times` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L363) |
| `@chebfun3v/transpose.m` | `transpose` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L286) |
| `@chebfun3v/uminus.m` | `-` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L586)<br>`uminus` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L304) |
| `@chebfun3v/uplus.m` | `+` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L583)<br>`uplus` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L311) |
| `@chebfun3v/vertcat.m` | `vcat` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L252)<br>`vcat` in [src/chebfun3/feval.jl](src/chebfun3/feval.jl#L658)<br>`vertcat` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L282) |
| `@chebfun3v/vscale.m` | `vscale` in [src/chebfun3/chebfun3v.jl](src/chebfun3/chebfun3v.jl#L130) |

### @chebfunpref

| MATLAB source | Julia counterpart |
| --- | --- |
| `@chebfunpref/chebfunpref.m` | `ChebfunPref` in [src/pref/chebfunpref.jl](src/pref/chebfunpref.jl#L114)<br>`chebfunpref` in [src/pref/chebfunpref.jl](src/pref/chebfunpref.jl#L205) |

### @chebmatrix

| MATLAB source | Julia counterpart |
| --- | --- |
| `@chebmatrix/addbc.m` | `addbc` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L1211) |
| `@chebmatrix/atPoint.m` | `atPoint` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L1184) |
| `@chebmatrix/blockClasses.m` | `blockClasses` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L251) |
| `@chebmatrix/blockSizes.m` | `blockSizes` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L227) |
| `@chebmatrix/cat.m` | `_chebmatrix_cat` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L773)<br>`cat` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L782) |
| `@chebmatrix/changeTech.m` | `changeTech` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L1219) |
| `@chebmatrix/chebfun.m` | `chebfun` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L1236) |
| `@chebmatrix/chebmatrix.m` | `ChebMatrix` in [src/linop/types.jl](src/linop/types.jl#L97)<br>`chebmatrix` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L29) |
| `@chebmatrix/deal.m` | `deal` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L1266) |
| `@chebmatrix/deflationFun.m` | `deflationFun` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L1318) |
| `@chebmatrix/disp.m` | `disp` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L1292)<br>`show` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L1280) |
| `@chebmatrix/display.m` | `show` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L1280) |
| `@chebmatrix/fliplr.m` | `fliplr` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L338) |
| `@chebmatrix/flipud.m` | `flipud` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L345) |
| `@chebmatrix/horzcat.m` | `_chebmatrix_horzcat` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L610)<br>`hcat` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L760)<br>`horzcat` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L697) |
| `@chebmatrix/identity.m` | `chebmatrix_identity` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L1039) |
| `@chebmatrix/isempty.m` | `isempty` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L201) |
| `@chebmatrix/iszero.m` | `iszero` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L326) |
| `@chebmatrix/matrix.m` | `matrix` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L1087) |
| `@chebmatrix/mergeDomains.m` | `chebmatrix_mergeDomains` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L793) |
| `@chebmatrix/minus.m` | `-` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L419)<br>`minus` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L884) |
| `@chebmatrix/mpower.m` | `^` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L1028)<br>`mpower` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L1016) |
| `@chebmatrix/mtimes.m` | `*` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L1006)<br>`_chebmatrix_mtimes` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L912)<br>`mtimes` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L906) |
| `@chebmatrix/norm.m` | `_chebmatrix_norm` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L1136)<br>`norm` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L1133) |
| `@chebmatrix/norms.m` | `norms` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L1167) |
| `@chebmatrix/pde15s.m` | `pde15s` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L1300) |
| `@chebmatrix/pde23t.m` | `pde23t` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L1308) |
| `@chebmatrix/plus.m` | `+` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L420)<br>`plus` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L839) |
| `@chebmatrix/size.m` | `size` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L197) |
| `@chebmatrix/subsasgn.m` | `setindex!` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L510)<br>`setproperty!` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L147)<br>`subsasgn` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L575) |
| `@chebmatrix/subsref.m` | `getindex` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L503)<br>`subsref` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L532) |
| `@chebmatrix/vertcat.m` | `_chebmatrix_vertcat` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L652)<br>`vcat` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L761)<br>`vertcat` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L699) |

### @chebop

| MATLAB source | Julia counterpart |
| --- | --- |
| `@chebop/adjoint.m` | `adjoint` in [src/chebop/chebop/arith.jl](src/chebop/chebop/arith.jl#L196) |
| `@chebop/and.m` | `&` in [src/chebop/chebop/arith.jl](src/chebop/chebop/arith.jl#L154)<br>`and` in [src/chebop/chebop/arith.jl](src/chebop/chebop/arith.jl#L149) |
| `@chebop/chebop.m` | `ChebOp` in [src/chebop/types_chebop.jl](src/chebop/types_chebop.jl#L25)<br>`chebop` in [src/chebop/chebop/chebop.jl](src/chebop/chebop/chebop.jl#L40) |
| `@chebop/clearPeriodicBCs.m` | `clearPeriodicBCs` in [src/chebop/chebop/parseBC.jl](src/chebop/chebop/parseBC.jl#L218) |
| `@chebop/ctranspose.m` | `adjoint` in [src/chebop/chebop/arith.jl](src/chebop/chebop/arith.jl#L196)<br>`ctranspose` in [src/chebop/chebop/arith.jl](src/chebop/chebop/arith.jl#L187) |
| `@chebop/dampingErrorBased.m` | `dampingErrorBased` in [src/chebop/chebop/solvebvp.jl](src/chebop/chebop/solvebvp.jl#L626) |
| `@chebop/deflate.m` | `deflate` in [src/chebop/chebop/followpath.jl](src/chebop/chebop/followpath.jl#L12) |
| `@chebop/determineDiscretization.m` | `determineDiscretization` in [src/chebop/chebop/parseBC.jl](src/chebop/chebop/parseBC.jl#L178) |
| `@chebop/disp.m` | `disp` in [src/chebop/chebop/display.jl](src/chebop/chebop/display.jl#L89)<br>`show` in [src/chebop/chebop/display.jl](src/chebop/chebop/display.jl#L10) |
| `@chebop/display.m` | `_chebop_display` in [src/chebop/chebop/displayInfo.jl](src/chebop/chebop/displayInfo.jl#L35)<br>`show` in [src/chebop/chebop/display.jl](src/chebop/chebop/display.jl#L10) |
| `@chebop/displayIVPinfo.m` | `chebop_displayIVPinfo` in [src/chebop/chebop/displayInfo.jl](src/chebop/chebop/displayInfo.jl#L119) |
| `@chebop/displayInfo.m` | `chebop_displayInfo` in [src/chebop/chebop/displayInfo.jl](src/chebop/chebop/displayInfo.jl#L16) |
| `@chebop/displayInfoExactInitial.m` | `chebop_displayInfoExactInitial` in [src/chebop/chebop/displayInfo.jl](src/chebop/chebop/displayInfo.jl#L103) |
| `@chebop/displayInfoFinal.m` | `chebop_displayInfoFinal` in [src/chebop/chebop/displayInfo.jl](src/chebop/chebop/displayInfo.jl#L70) |
| `@chebop/displayInfoInit.m` | `chebop_displayInfoInit` in [src/chebop/chebop/displayInfo.jl](src/chebop/chebop/displayInfo.jl#L38) |
| `@chebop/displayInfoIter.m` | `chebop_displayInfoIter` in [src/chebop/chebop/displayInfo.jl](src/chebop/chebop/displayInfo.jl#L50) |
| `@chebop/displayInfoLinear.m` | `chebop_displayInfoLinear` in [src/chebop/chebop/displayInfo.jl](src/chebop/chebop/displayInfo.jl#L88) |
| `@chebop/eig.m` | `eig` in [src/chebop/chebop/eigs.jl](src/chebop/chebop/eigs.jl#L90) |
| `@chebop/eigs.m` | `eigs` in [src/chebop/chebop/eigs.jl](src/chebop/chebop/eigs.jl#L30) |
| `@chebop/expm.m` | `expm` in [src/chebop/chebop/eigs.jl](src/chebop/chebop/eigs.jl#L102) |
| `@chebop/eye.m` | `eye` in [src/chebop/chebop/arith.jl](src/chebop/chebop/arith.jl#L163) |
| `@chebop/feval.m` | `feval` in [src/chebop/chebop/feval.jl](src/chebop/chebop/feval.jl#L17) |
| `@chebop/followpath.m` | `followpath` in [src/chebop/chebop/followpath.jl](src/chebop/chebop/followpath.jl#L47) |
| `@chebop/getBCType.m` | `getBCType` in [src/chebop/chebop/parseBC.jl](src/chebop/chebop/parseBC.jl#L159) |
| `@chebop/gmres.m` | `gmres` in [src/chebop/chebop/krylov.jl](src/chebop/chebop/krylov.jl#L90) |
| `@chebop/islinear.m` | `islinear` in [src/chebop/chebop/linearize.jl](src/chebop/chebop/linearize.jl#L392) |
| `@chebop/linearize.m` | `linearize` in [src/chebop/chebop/linearize.jl](src/chebop/chebop/linearize.jl#L19) |
| `@chebop/linop.m` | `linop` in [src/chebop/chebop/linearize.jl](src/chebop/chebop/linearize.jl#L370) |
| `@chebop/matrix.m` | `matrix` in [src/chebop/chebop/eigs.jl](src/chebop/chebop/eigs.jl#L142) |
| `@chebop/minres.m` | `minres` in [src/chebop/chebop/krylov.jl](src/chebop/chebop/krylov.jl#L590) |
| `@chebop/minus.m` | `-` in [src/chebop/chebop/arith.jl](src/chebop/chebop/arith.jl#L90)<br>`minus` in [src/chebop/chebop/arith.jl](src/chebop/chebop/arith.jl#L87) |
| `@chebop/mldivide.m` | `\` in [src/chebop/chebop/solvebvp.jl](src/chebop/chebop/solvebvp.jl#L42)<br>`mldivide` in [src/chebop/chebop/solvebvp.jl](src/chebop/chebop/solvebvp.jl#L24) |
| `@chebop/mrdivide.m` | `/` in [src/chebop/chebop/arith.jl](src/chebop/chebop/arith.jl#L138)<br>`mrdivide` in [src/chebop/chebop/arith.jl](src/chebop/chebop/arith.jl#L137) |
| `@chebop/mtimes.m` | `*` in [src/chebop/chebop/arith.jl](src/chebop/chebop/arith.jl#L41)<br>`mtimes` in [src/chebop/chebop/arith.jl](src/chebop/chebop/arith.jl#L17) |
| `@chebop/nargin.m` | `_chebop_nargin` in [src/chebop/chebop/chebop.jl](src/chebop/chebop/chebop.jl#L343)<br>`_chebop_nargin` in [src/chebop/chebop/vectorizeOp.jl](src/chebop/chebop/vectorizeOp.jl#L48)<br>`nargin` in [src/chebop/chebop/parseBC.jl](src/chebop/chebop/parseBC.jl#L116) |
| `@chebop/newtonBVP.m` | `newtonBVP` in [src/chebop/chebop/followpath.jl](src/chebop/chebop/followpath.jl#L266) |
| `@chebop/null.m` | `null` in [src/chebop/chebop/eigs.jl](src/chebop/chebop/eigs.jl#L192) |
| `@chebop/numVars.m` | `numVars` in [src/chebop/chebop/parseBC.jl](src/chebop/chebop/parseBC.jl#L126) |
| `@chebop/parseBC.m` | `parseBC` in [src/chebop/chebop/parseBC.jl](src/chebop/chebop/parseBC.jl#L13) |
| `@chebop/pcg.m` | `pcg` in [src/chebop/chebop/krylov.jl](src/chebop/chebop/krylov.jl#L377) |
| `@chebop/plus.m` | `+` in [src/chebop/chebop/arith.jl](src/chebop/chebop/arith.jl#L89)<br>`plus` in [src/chebop/chebop/arith.jl](src/chebop/chebop/arith.jl#L55) |
| `@chebop/polyeigs.m` | `polyeigs` in [src/chebop/chebop/eigs.jl](src/chebop/chebop/eigs.jl#L278) |
| `@chebop/rdivide.m` | `rdivide` in [src/chebop/chebop/arith.jl](src/chebop/chebop/arith.jl#L128) |
| `@chebop/solvebvp.m` | `solvebvp` in [src/chebop/chebop/solvebvp.jl](src/chebop/chebop/solvebvp.jl#L62) |
| `@chebop/solvebvpLinear.m` | `solvebvpLinear` in [src/chebop/chebop/solvebvp.jl](src/chebop/chebop/solvebvp.jl#L318) |
| `@chebop/solvebvpNonlinear.m` | `solvebvpNonlinear` in [src/chebop/chebop/solvebvp.jl](src/chebop/chebop/solvebvp.jl#L357) |
| `@chebop/solveivp.m` | `solveivp` in [src/chebop/chebop/solveivp.jl](src/chebop/chebop/solveivp.jl#L18) |
| `@chebop/subsref.m` | `subsref` and `getproperty(::ChebOp, ...)` in [src/chebop/chebop/subsref.jl](src/chebop/chebop/subsref.jl#L17)<br>`N(args...)` in [src/chebop/chebop/feval.jl](src/chebop/chebop/feval.jl#L164) |
| `@chebop/svds.m` | `svds` in [src/chebop/chebop/eigs.jl](src/chebop/chebop/eigs.jl#L229) |
| `@chebop/tangentBVP.m` | `tangentBVP` in [src/chebop/chebop/followpath.jl](src/chebop/chebop/followpath.jl#L305) |
| `@chebop/times.m` | `*` in [src/chebop/chebop/arith.jl](src/chebop/chebop/arith.jl#L41)<br>`times` in [src/chebop/chebop/arith.jl](src/chebop/chebop/arith.jl#L118) |
| `@chebop/uminus.m` | `-` in [src/chebop/chebop/arith.jl](src/chebop/chebop/arith.jl#L90)<br>`uminus` in [src/chebop/chebop/arith.jl](src/chebop/chebop/arith.jl#L97) |
| `@chebop/uplus.m` | `+` in [src/chebop/chebop/arith.jl](src/chebop/chebop/arith.jl#L89)<br>`uplus` in [src/chebop/chebop/arith.jl](src/chebop/chebop/arith.jl#L110) |
| `@chebop/vectorizeOp.m` | `chebop_vectorizeOp` in [src/chebop/chebop/vectorizeOp.jl](src/chebop/chebop/vectorizeOp.jl#L92) |
| `@chebop/wronskian.m` | `wronskian` in [src/chebop/chebop/eigs.jl](src/chebop/chebop/eigs.jl#L295) |

### @chebop2

| MATLAB source | Julia counterpart |
| --- | --- |
| `@chebop2/adi.m` | `chebop2_adi` in [src/chebop2/solvers.jl](src/chebop2/solvers.jl#L16) |
| `@chebop2/adiShifts.m` | `chebop2_adiShifts` in [src/chebop2/solvers.jl](src/chebop2/solvers.jl#L71) |
| `@chebop2/bartelsStewart.m` | `chebop2_bartelsStewart` in [src/chebop2/solvers.jl](src/chebop2/solvers.jl#L111) |
| `@chebop2/chebop2.m` | `ChebOp2` in [src/chebop2/types.jl](src/chebop2/types.jl#L47)<br>`chebop2` in [src/chebop2/chebop2.jl](src/chebop2/chebop2.jl#L51) |
| `@chebop2/checkBC.m` | `chebop2_checkBC` in [src/chebop2/bc.jl](src/chebop2/bc.jl#L220) |
| `@chebop2/constructBC.m` | `chebop2_constructBC` in [src/chebop2/bc.jl](src/chebop2/bc.jl#L59) |
| `@chebop2/createBC.m` | `chebop2_createBC` in [src/chebop2/bc.jl](src/chebop2/bc.jl#L13) |
| `@chebop2/denseSolve.m` | `chebop2_denseSolve` in [src/chebop2/solve.jl](src/chebop2/solve.jl#L218) |
| `@chebop2/discretize.m` | `chebop2_discretize` in [src/chebop2/discretize.jl](src/chebop2/discretize.jl#L20) |
| `@chebop2/display.m` | `show` in [src/chebop2/chebop2.jl](src/chebop2/chebop2.jl#L433) |
| `@chebop2/fadi.m` | `chebop2_fadi` in [src/chebop2/solvers.jl](src/chebop2/solvers.jl#L44) |
| `@chebop2/get.m` | `get` in [src/chebop2/chebop2.jl](src/chebop2/chebop2.jl#L357) |
| `@chebop2/laplace.m` | `chebop2_laplace` in [src/chebop2/chebop2.jl](src/chebop2/chebop2.jl#L501) |
| `@chebop2/minus.m` | `-` in [src/chebop2/arith.jl](src/chebop2/arith.jl#L162)<br>`minus` in [src/chebop2/arith.jl](src/chebop2/arith.jl#L122) |
| `@chebop2/mldivide.m` | `\` in [src/chebop2/solve.jl](src/chebop2/solve.jl#L13)<br>`mldivide` in [src/chebop2/solve.jl](src/chebop2/solve.jl#L11) |
| `@chebop2/mtimes.m` | `*` in [src/chebop2/arith.jl](src/chebop2/arith.jl#L208)<br>`mtimes` in [src/chebop2/arith.jl](src/chebop2/arith.jl#L174) |
| `@chebop2/plus.m` | `+` in [src/chebop2/arith.jl](src/chebop2/arith.jl#L161)<br>`plus` in [src/chebop2/arith.jl](src/chebop2/arith.jl#L10) |
| `@chebop2/rank.m` | `rank` in [src/chebop2/arith.jl](src/chebop2/arith.jl#L218) |
| `@chebop2/recoverCoeffs.m` | `chebop2_recoverCoeffs` in [src/chebop2/bc.jl](src/chebop2/bc.jl#L319) |
| `@chebop2/separableFormat.m` | `chebop2_separableFormat` in [src/chebop2/separableFormat.jl](src/chebop2/separableFormat.jl#L19) |
| `@chebop2/set.m` | `set` in [src/chebop2/chebop2.jl](src/chebop2/chebop2.jl#L283)<br>`setproperty!` in [src/chebop2/chebop2.jl](src/chebop2/chebop2.jl#L342) |
| `@chebop2/setupLaplace.m` | `chebop2_setupLaplace` in [src/chebop2/chebop2.jl](src/chebop2/chebop2.jl#L484) |
| `@chebop2/solvepde.m` | `solvepde` in [src/chebop2/solve.jl](src/chebop2/solve.jl#L37) |
| `@chebop2/subsasgn.m` | `setproperty!` in [src/chebop2/chebop2.jl](src/chebop2/chebop2.jl#L342) |
| `@chebop2/subsref.m` | `N(args...)` and Julia field access in [src/chebop2/chebop2.jl](src/chebop2/chebop2.jl#L381) |
| `@chebop2/truncate.m` | `chebop2_truncate` in [src/chebop2/separableFormat.jl](src/chebop2/separableFormat.jl#L128) |
| `@chebop2/uminus.m` | `-` in [src/chebop2/arith.jl](src/chebop2/arith.jl#L162)<br>`uminus` in [src/chebop2/arith.jl](src/chebop2/arith.jl#L130) |
| `@chebop2/uplus.m` | `+` in [src/chebop2/arith.jl](src/chebop2/arith.jl#L161)<br>`uplus` in [src/chebop2/arith.jl](src/chebop2/arith.jl#L159) |

### @cheboppref

| MATLAB source | Julia counterpart |
| --- | --- |
| `@cheboppref/cheboppref.m` | `ChebopPref` in [src/linop/types.jl](src/linop/types.jl#L255)<br>`cheboppref` in [src/linop/cheboppref.jl](src/linop/cheboppref.jl#L33) |

### @chebpref

| MATLAB source | Julia counterpart |
| --- | --- |
| `@chebpref/chebpref.m` | `ChebPref` and common preference methods in [src/pref/chebfunpref.jl](src/pref/chebfunpref.jl#L32) |

### @chebtech

| MATLAB source | Julia counterpart |
| --- | --- |
| `@chebtech/abs.m` | `abs` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L23) |
| `@chebtech/and.m` | `&` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L120)<br>`and` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L109) |
| `@chebtech/any.m` | `any` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L86) |
| `@chebtech/assignColumns.m` | `assignColumns` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L336) |
| `@chebtech/cancelExponents.m` | `cancelExponents` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L526) |
| `@chebtech/cell2mat.m` | `cell2mat` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L284) |
| `@chebtech/chebTcoeffs2chebUcoeffs.m` | `chebtech_chebTcoeffs2chebUcoeffs` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L404) |
| `@chebtech/chebcoeffs.m` | `chebcoeffs` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L364) |
| `@chebtech/chebtech.m` | `ChebTech` in [src/types_core.jl](src/types_core.jl#L15) and common constructor and operations in [src/chebtech/core.jl](src/chebtech/core.jl) |
| `@chebtech/classicCheck.m` | `classicCheck` in [src/chebtech/core.jl](src/chebtech/core.jl#L430) |
| `@chebtech/clenshaw.m` | `chebtech_clenshaw` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L405) |
| `@chebtech/compose.m` | `_chebtech_compose` in [src/chebtech/compose.jl](src/chebtech/compose.jl#L61) |
| `@chebtech/conj.m` | `conj` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L146) |
| `@chebtech/constructorTurbo.m` | `constructorTurbo` in [src/chebtech/core.jl](src/chebtech/core.jl#L1097) |
| `@chebtech/ctranspose.m` | `adjoint` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L197)<br>`ctranspose` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L199) |
| `@chebtech/cumsum.m` | `cumsum` in [src/chebtech/calculus.jl](src/chebtech/calculus.jl#L34) |
| `@chebtech/diff.m` | `diff` in [src/chebtech/calculus.jl](src/chebtech/calculus.jl#L81) |
| `@chebtech/dispData.m` | `dispData` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L546) |
| `@chebtech/extractBoundaryRoots.m` | `extractBoundaryRoots` in [src/chebtech/roots.jl](src/chebtech/roots.jl#L350) |
| `@chebtech/extractColumns.m` | `extractColumns` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L324) |
| `@chebtech/extrapolate.m` | `extrapolate` in [src/chebtech/core.jl](src/chebtech/core.jl#L807) |
| `@chebtech/feval.m` | `feval` in [src/chebtech/core.jl](src/chebtech/core.jl#L963) |
| `@chebtech/fix.m` | `fix` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L63) |
| `@chebtech/fliplr.m` | `fliplr` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L182) |
| `@chebtech/flipud.m` | `flipud` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L188) |
| `@chebtech/floor.m` | `floor` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L57) |
| `@chebtech/fracInt.m` | `fracInt` in [src/chebtech/calculus.jl](src/chebtech/calculus.jl#L141) |
| `@chebtech/getvscl.m` | `getvscl` in [src/chebtech/core.jl](src/chebtech/core.jl#L896) |
| `@chebtech/happinessCheck.m` | `happinessCheck` in [src/chebtech/core.jl](src/chebtech/core.jl#L341) |
| `@chebtech/horzcat.m` | `hcat` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L321) |
| `@chebtech/imag.m` | `imag` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L135) |
| `@chebtech/innerProduct.m` | `innerProduct` in [src/chebtech/calculus.jl](src/chebtech/calculus.jl#L183) |
| `@chebtech/isdecay.m` | `isdecay` in [src/chebtech/roots.jl](src/chebtech/roots.jl#L442) |
| `@chebtech/isempty.m` | `isempty` in [src/chebtech/core.jl](src/chebtech/core.jl#L903) |
| `@chebtech/isequal.m` | `isequal` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L179) |
| `@chebtech/isfinite.m` | `isfinite` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L155) |
| `@chebtech/isinf.m` | `isinf` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L157) |
| `@chebtech/isnan.m` | `isnan` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L159) |
| `@chebtech/isreal.m` | `isreal` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L153) |
| `@chebtech/iszero.m` | `iszero` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L168) |
| `@chebtech/jaccoeffs.m` | `jaccoeffs` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L432) |
| `@chebtech/ldivide.m` | `ldivide` in [src/chebtech/arith.jl](src/chebtech/arith.jl#L229) |
| `@chebtech/legcoeffs.m` | `legcoeffs` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L413) |
| `@chebtech/length.m` | `length` in [src/chebtech/core.jl](src/chebtech/core.jl#L905) |
| `@chebtech/linopV4Check.m` | `linopV4Check` in [src/chebtech/core.jl](src/chebtech/core.jl#L690) |
| `@chebtech/logical.m` | `logical` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L73) |
| `@chebtech/looseCheck.m` | `looseCheck` in [src/chebtech/core.jl](src/chebtech/core.jl#L558) |
| `@chebtech/lval.m` | `lval` in [src/chebtech/core.jl](src/chebtech/core.jl#L912) |
| `@chebtech/mat2cell.m` | `mat2cell` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L245) |
| `@chebtech/max.m` | `findmax` in [src/chebtech/roots.jl](src/chebtech/roots.jl#L326)<br>`maximum` in [src/chebtech/roots.jl](src/chebtech/roots.jl#L325) |
| `@chebtech/min.m` | `findmin` in [src/chebtech/roots.jl](src/chebtech/roots.jl#L336)<br>`minimum` in [src/chebtech/roots.jl](src/chebtech/roots.jl#L335) |
| `@chebtech/minandmax.m` | `minandmax` in [src/chebtech/roots.jl](src/chebtech/roots.jl#L255) |
| `@chebtech/minus.m` | `-` in [src/chebtech/arith.jl](src/chebtech/arith.jl#L85)<br>`minus` in [src/chebtech/arith.jl](src/chebtech/arith.jl#L77) |
| `@chebtech/mldivide.m` | `\` in [src/chebtech/arith.jl](src/chebtech/arith.jl#L341)<br>`_chebtech_mldivide` in [src/chebtech/arith.jl](src/chebtech/arith.jl#L332)<br>`mldivide` in [src/chebtech/arith.jl](src/chebtech/arith.jl#L329) |
| `@chebtech/mrdivide.m` | `/` in [src/chebtech/arith.jl](src/chebtech/arith.jl#L316)<br>`_chebtech_mrdivide` in [src/chebtech/arith.jl](src/chebtech/arith.jl#L290)<br>`mrdivide` in [src/chebtech/arith.jl](src/chebtech/arith.jl#L287) |
| `@chebtech/mtimes.m` | `*` in [src/chebtech/arith.jl](src/chebtech/arith.jl#L274)<br>`mtimes` in [src/chebtech/arith.jl](src/chebtech/arith.jl#L240) |
| `@chebtech/normest.m` | `normest` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L543) |
| `@chebtech/not.m` | `!` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L106)<br>`not` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L101) |
| `@chebtech/or.m` | `or` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L115)<br>`|` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L121) |
| `@chebtech/parseDataInputs.m` | `chebtech_parseDataInputs` in [src/chebtech/core.jl](src/chebtech/core.jl#L121)<br>`parseDataInputs` in [src/chebtech/core.jl](src/chebtech/core.jl#L131) |
| `@chebtech/plateauCheck.m` | `plateauCheck` in [src/chebtech/core.jl](src/chebtech/core.jl#L567) |
| `@chebtech/plus.m` | `+` in [src/chebtech/arith.jl](src/chebtech/arith.jl#L81)<br>`plus` in [src/chebtech/arith.jl](src/chebtech/arith.jl#L24) |
| `@chebtech/points.m` | `points` in [src/chebtech/core.jl](src/chebtech/core.jl#L921) |
| `@chebtech/poly.m` | `poly` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L477) |
| `@chebtech/polyfit.m` | `polyfit` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L509) |
| `@chebtech/populate.m` | `populate` in [src/chebtech/core.jl](src/chebtech/core.jl#L230) |
| `@chebtech/power.m` | `power` in [src/chebtech/arith.jl](src/chebtech/arith.jl#L352) |
| `@chebtech/prolong.m` | `prolong` in [src/chebtech/core.jl](src/chebtech/core.jl#L862) |
| `@chebtech/qr.m` | `qr` in [src/chebtech/calculus.jl](src/chebtech/calculus.jl#L221) |
| `@chebtech/rdivide.m` | `rdivide` in [src/chebtech/arith.jl](src/chebtech/arith.jl#L188) |
| `@chebtech/real.m` | `real` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L124) |
| `@chebtech/restrict.m` | `restrict` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L211) |
| `@chebtech/roots.m` | `roots` in [src/chebtech/roots.jl](src/chebtech/roots.jl#L22) |
| `@chebtech/round.m` | `round` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L51) |
| `@chebtech/rval.m` | `rval` in [src/chebtech/core.jl](src/chebtech/core.jl#L918) |
| `@chebtech/sample.m` | `sample` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L535) |
| `@chebtech/sampleTest.m` | `sampleTest` in [src/chebtech/core.jl](src/chebtech/core.jl#L789) |
| `@chebtech/sign.m` | `sign` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L39) |
| `@chebtech/simplify.m` | `simplify` in [src/chebtech/core.jl](src/chebtech/core.jl#L1063) |
| `@chebtech/size.m` | `size` in [src/chebtech/core.jl](src/chebtech/core.jl#L907) |
| `@chebtech/standardCheck.m` | `standardCheck` in [src/chebtech/core.jl](src/chebtech/core.jl#L397) |
| `@chebtech/strictCheck.m` | `strictCheck` in [src/chebtech/core.jl](src/chebtech/core.jl#L522) |
| `@chebtech/sum.m` | `sum` in [src/chebtech/calculus.jl](src/chebtech/calculus.jl#L10) |
| `@chebtech/techPref.m` | `chebtech_techPref` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L406)<br>`techPref` in [src/chebtech/core.jl](src/chebtech/core.jl#L96) |
| `@chebtech/times.m` | `*` in [src/chebtech/arith.jl](src/chebtech/arith.jl#L274)<br>`times` in [src/chebtech/arith.jl](src/chebtech/arith.jl#L98) |
| `@chebtech/transpose.m` | `transpose` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L201) |
| `@chebtech/trigcoeffs.m` | `trigcoeffs` in [src/chebtech/misc.jl](src/chebtech/misc.jl#L455) |
| `@chebtech/uminus.m` | `-` in [src/chebtech/arith.jl](src/chebtech/arith.jl#L85)<br>`uminus` in [src/chebtech/arith.jl](src/chebtech/arith.jl#L70) |
| `@chebtech/uplus.m` | `+` in [src/chebtech/arith.jl](src/chebtech/arith.jl#L81)<br>`uplus` in [src/chebtech/arith.jl](src/chebtech/arith.jl#L67) |
| `@chebtech/vscale.m` | `vscale` in [src/chebtech/core.jl](src/chebtech/core.jl#L884) |

### @chebtech1

| MATLAB source | Julia counterpart |
| --- | --- |
| `@chebtech1/alias.m` | `alias` in [src/chebtech/chebtech1.jl](src/chebtech/chebtech1.jl#L124) |
| `@chebtech1/angles.m` | `angles` in [src/chebtech/chebtech1.jl](src/chebtech/chebtech1.jl#L29) |
| `@chebtech1/bary.m` | `bary` in [src/chebtech/chebtech1.jl](src/chebtech/chebtech1.jl#L190) |
| `@chebtech1/barywts.m` | `barywts` in [src/chebtech/chebtech1.jl](src/chebtech/chebtech1.jl#L32) |
| `@chebtech1/chebpts.m` | `chebpts` in [src/chebtech/chebtech1.jl](src/chebtech/chebtech1.jl#L12) |
| `@chebtech1/chebtech1.m` | `chebtech1` in [src/chebtech/core.jl](src/chebtech/core.jl#L206) |
| `@chebtech1/coeffs2vals.m` | `coeffs2vals` in [src/chebtech/chebtech1.jl](src/chebtech/chebtech1.jl#L92) |
| `@chebtech1/compose.m` | `compose` in [src/chebtech/compose.jl](src/chebtech/compose.jl#L44) |
| `@chebtech1/get.m` | `get` in [src/chebtech/core.jl](src/chebtech/core.jl#L929) (inherited) |
| `@chebtech1/make.m` | `make` in [src/chebtech/core.jl](src/chebtech/core.jl#L217) |
| `@chebtech1/quadwts.m` | `quadwts` in [src/chebtech/chebtech1.jl](src/chebtech/chebtech1.jl#L43) |
| `@chebtech1/refine.m` | `refine` in [src/chebtech/core.jl](src/chebtech/core.jl#L292) (inherited) |
| `@chebtech1/tensorGrid.m` | `tensorGrid` in [src/chebtech/chebtech1.jl](src/chebtech/chebtech1.jl#L206) |
| `@chebtech1/vals2coeffs.m` | `vals2coeffs` in [src/chebtech/chebtech1.jl](src/chebtech/chebtech1.jl#L63) |

### @chebtech2

| MATLAB source | Julia counterpart |
| --- | --- |
| `@chebtech2/alias.m` | `alias` in [src/chebtech/chebtech2.jl](src/chebtech/chebtech2.jl#L164) |
| `@chebtech2/angles.m` | `angles` in [src/chebtech/chebtech2.jl](src/chebtech/chebtech2.jl#L52) |
| `@chebtech2/bary.m` | `bary` in [src/chebtech/chebtech2.jl](src/chebtech/chebtech2.jl#L189) |
| `@chebtech2/barywts.m` | `barywts` in [src/chebtech/chebtech2.jl](src/chebtech/chebtech2.jl#L29) |
| `@chebtech2/chebpts.m` | `chebpts` in [src/chebtech/chebtech2.jl](src/chebtech/chebtech2.jl#L11) |
| `@chebtech2/chebtech2.m` | `chebtech2` in [src/chebtech/core.jl](src/chebtech/core.jl#L214) |
| `@chebtech2/coeffs2vals.m` | `coeffs2vals` in [src/chebtech/chebtech2.jl](src/chebtech/chebtech2.jl#L95) |
| `@chebtech2/compose.m` | `compose` in [src/chebtech/compose.jl](src/chebtech/compose.jl#L25) |
| `@chebtech2/get.m` | `get` in [src/chebtech/core.jl](src/chebtech/core.jl#L929) (inherited) |
| `@chebtech2/make.m` | `make` in [src/chebtech/core.jl](src/chebtech/core.jl#L218) |
| `@chebtech2/quadwts.m` | `quadwts` in [src/chebtech/chebtech2.jl](src/chebtech/chebtech2.jl#L39) |
| `@chebtech2/refine.m` | `refine` in [src/chebtech/core.jl](src/chebtech/core.jl#L292) (inherited) |
| `@chebtech2/tensorGrid.m` | `tensorGrid` in [src/chebtech/chebtech2.jl](src/chebtech/chebtech2.jl#L203) |
| `@chebtech2/vals2coeffs.m` | `vals2coeffs` in [src/chebtech/chebtech2.jl](src/chebtech/chebtech2.jl#L65) |

### @classicfun

| MATLAB source | Julia counterpart |
| --- | --- |
| `@classicfun/abs.m` | `abs` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L62) |
| `@classicfun/and.m` | `&` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L66)<br>`and` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L65) |
| `@classicfun/any.m` | `any` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L83) |
| `@classicfun/assignColumns.m` | `assignColumns` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L93) |
| `@classicfun/chebcoeffs.m` | `chebcoeffs` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L98) |
| `@classicfun/classicfun.m` | `ClassicFun` in [src/types_core.jl](src/types_core.jl#L52) and `classicfun_constructor` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L33) |
| `@classicfun/conj.m` | `conj` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L101) |
| `@classicfun/ctranspose.m` | `adjoint` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L104)<br>`ctranspose` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L107) |
| `@classicfun/dispData.m` | `dispData` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L115) |
| `@classicfun/extractColumns.m` | `extractColumns` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L118) |
| `@classicfun/fix.m` | `fix` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L121) |
| `@classicfun/fliplr.m` | `fliplr` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L130) |
| `@classicfun/floor.m` | `floor` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L124) |
| `@classicfun/get.m` | `get` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L154) |
| `@classicfun/horzcat.m` | `hcat` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L178)<br>`horzcat` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L190) |
| `@classicfun/imag.m` | `imag` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L133) |
| `@classicfun/isdelta.m` | `isdelta` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L193) |
| `@classicfun/isempty.m` | `isempty` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L196) |
| `@classicfun/isequal.m` | `isequal` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L199) |
| `@classicfun/isfinite.m` | `isfinite` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L204) |
| `@classicfun/isinf.m` | `isinf` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L207) |
| `@classicfun/isnan.m` | `isnan` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L210) |
| `@classicfun/isreal.m` | `isreal` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L213) |
| `@classicfun/issing.m` | `issing` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L216) |
| `@classicfun/iszero.m` | `iszero` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L219) |
| `@classicfun/length.m` | `length` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L222) |
| `@classicfun/logical.m` | `logical` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L142) |
| `@classicfun/lval.m` | `lval` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L229) |
| `@classicfun/mat2cell.m` | `mat2cell` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L247) |
| `@classicfun/max.m` | `findmax` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L290)<br>`maximum` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L294) |
| `@classicfun/min.m` | `findmin` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L302)<br>`minimum` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L306) |
| `@classicfun/minandmax.m` | `minandmax` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L278) |
| `@classicfun/minus.m` | `-` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L452)<br>`minus` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L341) |
| `@classicfun/mtimes.m` | `*` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L456)<br>`mtimes` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L375) |
| `@classicfun/normest.m` | `normest` in [src/classicfun/fun.jl](src/classicfun/fun.jl#L545) |
| `@classicfun/not.m` | `!` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L74)<br>`not` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L73) |
| `@classicfun/or.m` | `or` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L69)<br>`|` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L70) |
| `@classicfun/plus.m` | `+` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L448)<br>`plus` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L315) |
| `@classicfun/polyfit.m` | `polyfit` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L145) |
| `@classicfun/power.m` | `power` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L408) |
| `@classicfun/rdivide.m` | `rdivide` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L426) |
| `@classicfun/real.m` | `real` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L136) |
| `@classicfun/removeDeltas.m` | `removeDeltas` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L501) |
| `@classicfun/roots.m` | `_classicfun_roots` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L468)<br>`roots` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L467) |
| `@classicfun/round.m` | `round` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L127) |
| `@classicfun/rval.m` | `rval` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L232) |
| `@classicfun/sample.m` | `sample` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L482) |
| `@classicfun/sign.m` | `sign` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L139) |
| `@classicfun/simplify.m` | `simplify` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L148) |
| `@classicfun/size.m` | `size` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L225) |
| `@classicfun/times.m` | `*` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L456)<br>`times` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L350) |
| `@classicfun/transpose.m` | `transpose` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L110) |
| `@classicfun/trigcoeffs.m` | `trigcoeffs` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L491) |
| `@classicfun/truncCoeffs.m` | `truncCoeffs` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L494) |
| `@classicfun/uminus.m` | `-` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L452)<br>`uminus` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L335) |
| `@classicfun/uplus.m` | `+` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L448)<br>`uplus` in [src/classicfun/classicfun.jl](src/classicfun/classicfun.jl#L338) |

### @coeffsDiscretization

| MATLAB source | Julia counterpart |
| --- | --- |
| `@coeffsDiscretization/coeffsDiscretization.m` | `CoeffsDiscretization` in [src/linop/types.jl](src/linop/types.jl#L150) and `_coeffsDiscretization_init` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L6) |
| `@coeffsDiscretization/expm.m` | `expm` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L260) |
| `@coeffsDiscretization/extractBlock.m` | `extractBlock` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L183) |
| `@coeffsDiscretization/getCoeffs.m` | `coeffsDiscretization_getCoeffs` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L92) |
| `@coeffsDiscretization/getOutputSpace.m` | `coeffsDiscretization_getOutputSpace` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L120) |
| `@coeffsDiscretization/instantiate.m` | `instantiate` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L196) |
| `@coeffsDiscretization/merge.m` | `merge` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L286) |
| `@coeffsDiscretization/scale.m` | `scale` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L295) |
| `@coeffsDiscretization/sptoeplitz.m` | `coeffsDiscretization_sptoeplitz` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L136) |

### @deltafun

| MATLAB source | Julia counterpart |
| --- | --- |
| `@deltafun/abs.m` | `abs` in [src/deltafun/arith.jl](src/deltafun/arith.jl#L355) |
| `@deltafun/anyDelta.m` | `anyDelta` in [src/deltafun/deltafun.jl](src/deltafun/deltafun.jl#L527) |
| `@deltafun/changeMap.m` | `changeMap` in [src/deltafun/calculus.jl](src/deltafun/calculus.jl#L746) |
| `@deltafun/chebcoeffs.m` | `chebcoeffs` in [src/deltafun/queries.jl](src/deltafun/queries.jl#L167) |
| `@deltafun/cleanColumns.m` | `cleanColumns` in [src/deltafun/deltafun.jl](src/deltafun/deltafun.jl#L374)<br>`deltafun_cleanColumns` in [src/deltafun/deltafun.jl](src/deltafun/deltafun.jl#L154) |
| `@deltafun/cleanRows.m` | `cleanRows` in [src/deltafun/deltafun.jl](src/deltafun/deltafun.jl#L374)<br>`deltafun_cleanRows` in [src/deltafun/deltafun.jl](src/deltafun/deltafun.jl#L187) |
| `@deltafun/compose.m` | `compose` in [src/deltafun/queries.jl](src/deltafun/queries.jl#L219) |
| `@deltafun/conj.m` | `conj` in [src/deltafun/arith.jl](src/deltafun/arith.jl#L384) |
| `@deltafun/conv.m` | `_deltafun_conv` in [src/deltafun/calculus.jl](src/deltafun/calculus.jl#L377)<br>`conv` in [src/deltafun/calculus.jl](src/deltafun/calculus.jl#L562) |
| `@deltafun/ctranspose.m` | `adjoint` in [src/deltafun/queries.jl](src/deltafun/queries.jl#L215) |
| `@deltafun/cumsum.m` | `cumsum` in [src/deltafun/calculus.jl](src/deltafun/calculus.jl#L108) |
| `@deltafun/deltafun.m` | `deltafun` in [src/deltafun/deltafun.jl](src/deltafun/deltafun.jl#L65) |
| `@deltafun/diff.m` | `diff` in [src/deltafun/calculus.jl](src/deltafun/calculus.jl#L244) |
| `@deltafun/dispData.m` | `dispData` in [src/deltafun/queries.jl](src/deltafun/queries.jl#L196) |
| `@deltafun/domain.m` | `domain` in [src/deltafun/queries.jl](src/deltafun/queries.jl#L128) |
| `@deltafun/feval.m` | `feval` in [src/deltafun/calculus.jl](src/deltafun/calculus.jl#L20) |
| `@deltafun/fliplr.m` | `fliplr` in [src/deltafun/queries.jl](src/deltafun/queries.jl#L209) |
| `@deltafun/flipud.m` | `flipud` in [src/deltafun/calculus.jl](src/deltafun/calculus.jl#L764) |
| `@deltafun/get.m` | `get` in [src/deltafun/queries.jl](src/deltafun/queries.jl#L137)<br>`getproperty` in [src/deltafun/queries.jl](src/deltafun/queries.jl#L148) |
| `@deltafun/imag.m` | `imag` in [src/deltafun/arith.jl](src/deltafun/arith.jl#L374) |
| `@deltafun/innerProduct.m` | `_deltafun_innerProduct` in [src/deltafun/calculus.jl](src/deltafun/calculus.jl#L280)<br>`innerProduct` in [src/deltafun/calculus.jl](src/deltafun/calculus.jl#L358) |
| `@deltafun/isdelta.m` | `isdelta` in [src/deltafun/deltafun.jl](src/deltafun/deltafun.jl#L537) |
| `@deltafun/isempty.m` | `isempty` in [src/deltafun/queries.jl](src/deltafun/queries.jl#L8) |
| `@deltafun/isequal.m` | `isequal` in [src/deltafun/queries.jl](src/deltafun/queries.jl#L16) |
| `@deltafun/isfinite.m` | `isfinite` in [src/deltafun/queries.jl](src/deltafun/queries.jl#L65) |
| `@deltafun/isinf.m` | `isinf` in [src/deltafun/queries.jl](src/deltafun/queries.jl#L84) |
| `@deltafun/isnan.m` | `isnan` in [src/deltafun/queries.jl](src/deltafun/queries.jl#L87) |
| `@deltafun/isreal.m` | `isreal` in [src/deltafun/queries.jl](src/deltafun/queries.jl#L90) |
| `@deltafun/issing.m` | `issing` in [src/deltafun/queries.jl](src/deltafun/queries.jl#L100) |
| `@deltafun/iszero.m` | `iszero` in [src/deltafun/queries.jl](src/deltafun/queries.jl#L103) |
| `@deltafun/ldivide.m` | `_deltafun_ldivide` in [src/deltafun/arith.jl](src/deltafun/arith.jl#L318)<br>`ldivide` in [src/deltafun/arith.jl](src/deltafun/arith.jl#L323) |
| `@deltafun/length.m` | `length` in [src/deltafun/queries.jl](src/deltafun/queries.jl#L121) |
| `@deltafun/lval.m` | `lval` in [src/deltafun/queries.jl](src/deltafun/queries.jl#L162) |
| `@deltafun/make.m` | `make` in [src/deltafun/deltafun.jl](src/deltafun/deltafun.jl#L140) |
| `@deltafun/mat2cell.m` | `mat2cell` in [src/deltafun/queries.jl](src/deltafun/queries.jl#L181) |
| `@deltafun/max.m` | `findmax` in [src/deltafun/calculus.jl](src/deltafun/calculus.jl#L713)<br>`maximum` in [src/deltafun/calculus.jl](src/deltafun/calculus.jl#L718) |
| `@deltafun/mergeColumns.m` | `deltafun_mergeColumns` in [src/deltafun/deltafun.jl](src/deltafun/deltafun.jl#L212)<br>`mergeColumns` in [src/deltafun/deltafun.jl](src/deltafun/deltafun.jl#L374) |
| `@deltafun/mergeDeltas.m` | `deltafun_mergeDeltas` in [src/deltafun/deltafun.jl](src/deltafun/deltafun.jl#L277)<br>`mergeDeltas` in [src/deltafun/deltafun.jl](src/deltafun/deltafun.jl#L374) |
| `@deltafun/min.m` | `findmin` in [src/deltafun/calculus.jl](src/deltafun/calculus.jl#L725)<br>`minimum` in [src/deltafun/calculus.jl](src/deltafun/calculus.jl#L730) |
| `@deltafun/minandmax.m` | `minandmax` in [src/deltafun/calculus.jl](src/deltafun/calculus.jl#L665) |
| `@deltafun/minus.m` | `-` in [src/deltafun/arith.jl](src/deltafun/arith.jl#L338)<br>`_deltafun_minus` in [src/deltafun/arith.jl](src/deltafun/arith.jl#L60)<br>`minus` in [src/deltafun/arith.jl](src/deltafun/arith.jl#L64) |
| `@deltafun/mrdivide.m` | `/` in [src/deltafun/arith.jl](src/deltafun/arith.jl#L341)<br>`mrdivide` in [src/deltafun/arith.jl](src/deltafun/arith.jl#L323) |
| `@deltafun/mtimes.m` | `*` in [src/deltafun/arith.jl](src/deltafun/arith.jl#L341)<br>`_deltafun_mtimes` in [src/deltafun/arith.jl](src/deltafun/arith.jl#L210)<br>`mtimes` in [src/deltafun/arith.jl](src/deltafun/arith.jl#L235) |
| `@deltafun/normest.m` | `normest` in [src/deltafun/queries.jl](src/deltafun/queries.jl#L170) |
| `@deltafun/numIntersect.m` | `deltafun_numIntersect` in [src/deltafun/deltafun.jl](src/deltafun/deltafun.jl#L325)<br>`numIntersect` in [src/deltafun/deltafun.jl](src/deltafun/deltafun.jl#L374) |
| `@deltafun/plus.m` | `+` in [src/deltafun/arith.jl](src/deltafun/arith.jl#L337)<br>`_deltafun_plus` in [src/deltafun/arith.jl](src/deltafun/arith.jl#L25)<br>`plus` in [src/deltafun/arith.jl](src/deltafun/arith.jl#L64) |
| `@deltafun/rdivide.m` | `_deltafun_rdivide` in [src/deltafun/arith.jl](src/deltafun/arith.jl#L252)<br>`rdivide` in [src/deltafun/arith.jl](src/deltafun/arith.jl#L323) |
| `@deltafun/real.m` | `real` in [src/deltafun/arith.jl](src/deltafun/arith.jl#L364) |
| `@deltafun/removeDeltas.m` | `removeDeltas` in [src/deltafun/deltafun.jl](src/deltafun/deltafun.jl#L540) |
| `@deltafun/restrict.m` | `restrict` in [src/deltafun/calculus.jl](src/deltafun/calculus.jl#L579) |
| `@deltafun/roots.m` | `roots` in [src/deltafun/calculus.jl](src/deltafun/calculus.jl#L651) |
| `@deltafun/rval.m` | `rval` in [src/deltafun/queries.jl](src/deltafun/queries.jl#L164) |
| `@deltafun/sameDeltaLocs.m` | `sameDeltaLocs` in [src/deltafun/deltafun.jl](src/deltafun/deltafun.jl#L433) |
| `@deltafun/sample.m` | `sample` in [src/deltafun/queries.jl](src/deltafun/queries.jl#L173) |
| `@deltafun/simplify.m` | `simplify` in [src/deltafun/calculus.jl](src/deltafun/calculus.jl#L791) |
| `@deltafun/simplifyDeltas.m` | `simplifyDeltas` in [src/deltafun/deltafun.jl](src/deltafun/deltafun.jl#L386) |
| `@deltafun/size.m` | `size` in [src/deltafun/queries.jl](src/deltafun/queries.jl#L124) |
| `@deltafun/subsref.m` | `f(x)` and `getproperty` in [src/deltafun/queries.jl](src/deltafun/queries.jl#L147) and `restrict` in [src/deltafun/calculus.jl](src/deltafun/calculus.jl#L579) for brace syntax |
| `@deltafun/sum.m` | `sum` in [src/deltafun/calculus.jl](src/deltafun/calculus.jl#L87) |
| `@deltafun/times.m` | `*` in [src/deltafun/arith.jl](src/deltafun/arith.jl#L341)<br>`_deltafun_times` in [src/deltafun/arith.jl](src/deltafun/arith.jl#L98)<br>`times` in [src/deltafun/arith.jl](src/deltafun/arith.jl#L195) |
| `@deltafun/transferDeltas.m` | `transferDeltas` in [src/deltafun/deltafun.jl](src/deltafun/deltafun.jl#L479) |
| `@deltafun/transpose.m` | `transpose` in [src/deltafun/queries.jl](src/deltafun/queries.jl#L212) |
| `@deltafun/uminus.m` | `-` in [src/deltafun/arith.jl](src/deltafun/arith.jl#L338)<br>`uminus` in [src/deltafun/arith.jl](src/deltafun/arith.jl#L77) |
| `@deltafun/uplus.m` | `+` in [src/deltafun/arith.jl](src/deltafun/arith.jl#L337)<br>`uplus` in [src/deltafun/arith.jl](src/deltafun/arith.jl#L87) |
| `@deltafun/zeroDeltaFun.m` | `deltafun_zeroDeltaFun` in [src/deltafun/deltafun.jl](src/deltafun/deltafun.jl#L360)<br>`zeroDeltaFun` in [src/deltafun/deltafun.jl](src/deltafun/deltafun.jl#L374) |

### @diskfun

| MATLAB source | Julia counterpart |
| --- | --- |
| `@diskfun/BMCsvd.m` | `BMCsvd` in [src/diskfun/linalg.jl](src/diskfun/linalg.jl#L87) |
| `@diskfun/abs.m` | `abs` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L566) (inherited) |
| `@diskfun/biharm.m` | `biharm` in [src/diskfun/calculus.jl](src/diskfun/calculus.jl#L459) |
| `@diskfun/biharmonic.m` | `biharmonic` in [src/diskfun/calculus.jl](src/diskfun/calculus.jl#L466) |
| `@diskfun/cart2pol.m` | `_diskfun_cart2pol` in [src/diskfun/diskfun.jl](src/diskfun/diskfun.jl#L10)<br>`cart2pol` in [src/diskfun/diskfun.jl](src/diskfun/diskfun.jl#L587) |
| `@diskfun/cdr.m` | `cdr` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L145) (inherited) |
| `@diskfun/chebcoeffs2.m` | `chebcoeffs2` in [src/diskfun/diskfun.jl](src/diskfun/diskfun.jl#L659) |
| `@diskfun/chol.m` | `chol` in [src/diskfun/linalg.jl](src/diskfun/linalg.jl#L226) |
| `@diskfun/circshift.m` | `circshift` in [src/diskfun/linalg.jl](src/diskfun/linalg.jl#L510) |
| `@diskfun/coeffs2.m` | `coeffs2` in [src/diskfun/diskfun.jl](src/diskfun/diskfun.jl#L621) |
| `@diskfun/coeffs2diskfun.m` | `diskfun_coeffs2diskfun` in [src/diskfun/diskfun.jl](src/diskfun/diskfun.jl#L728) |
| `@diskfun/coeffs2vals.m` | `diskfun_coeffs2vals` in [src/diskfun/diskfun.jl](src/diskfun/diskfun.jl#L674) |
| `@diskfun/combine.m` | `combine` in [src/diskfun/diskfun.jl](src/diskfun/diskfun.jl#L478) |
| `@diskfun/complex.m` | `complex` in [src/diskfun/arith.jl](src/diskfun/arith.jl#L326) |
| `@diskfun/compose.m` | `compose` in [src/diskfun/arith.jl](src/diskfun/arith.jl#L192) |
| `@diskfun/conj.m` | `conj` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@diskfun/constructor.m` | `_diskfun_constructor` in [src/diskfun/constructor.jl](src/diskfun/constructor.jl#L78) |
| `@diskfun/cos.m` | `cos` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@diskfun/cosh.m` | `cosh` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@diskfun/cumprod.m` | `cumprod` in [src/diskfun/calculus.jl](src/diskfun/calculus.jl#L213) |
| `@diskfun/cumsum.m` | `cumsum` in [src/diskfun/calculus.jl](src/diskfun/calculus.jl#L207) |
| `@diskfun/cumsum2.m` | `cumsum2` in [src/diskfun/calculus.jl](src/diskfun/calculus.jl#L210) |
| `@diskfun/curl.m` | `curl` in [src/diskfun/calculus.jl](src/diskfun/calculus.jl#L475) |
| `@diskfun/diag.m` | `diag` in [src/diskfun/calculus.jl](src/diskfun/calculus.jl#L227) |
| `@diskfun/diff.m` | `diff` in [src/diskfun/calculus.jl](src/diskfun/calculus.jl#L270) |
| `@diskfun/diffx.m` | `diffx` in [src/diskfun/calculus.jl](src/diskfun/calculus.jl#L402) |
| `@diskfun/diffy.m` | `diffy` in [src/diskfun/calculus.jl](src/diskfun/calculus.jl#L410) |
| `@diskfun/diskfun.m` | `DiskFun` in [src/diskfun/constructor.jl](src/diskfun/constructor.jl#L48)<br>`DiskFun` in [src/diskfun/types.jl](src/diskfun/types.jl#L35)<br>`diskfun` in [src/diskfun/constructor.jl](src/diskfun/constructor.jl#L37) |
| `@diskfun/disp.m` | `show` in [src/diskfun/diskfun.jl](src/diskfun/diskfun.jl#L761) |
| `@diskfun/display.m` | `show` in [src/diskfun/diskfun.jl](src/diskfun/diskfun.jl#L761) |
| `@diskfun/domainarea.m` | `domainarea` in [src/diskfun/diskfun.jl](src/diskfun/diskfun.jl#L205) |
| `@diskfun/exp.m` | `exp` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@diskfun/extractPole.m` | `extractPole` in [src/diskfun/diskfun.jl](src/diskfun/diskfun.jl#L388) |
| `@diskfun/feval.m` | `feval` in [src/diskfun/diskfun.jl](src/diskfun/diskfun.jl#L31) |
| `@diskfun/fevalm.m` | `fevalm` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L335) (inherited) |
| `@diskfun/flipdim.m` | `flipdim` in [src/diskfun/linalg.jl](src/diskfun/linalg.jl#L584) |
| `@diskfun/fliplr.m` | `fliplr` in [src/diskfun/linalg.jl](src/diskfun/linalg.jl#L553) |
| `@diskfun/flipud.m` | `flipud` in [src/diskfun/linalg.jl](src/diskfun/linalg.jl#L569) |
| `@diskfun/flipxy.m` | `flipxy` in [src/diskfun/linalg.jl](src/diskfun/linalg.jl#L537) |
| `@diskfun/get.m` | `get` in [src/diskfun/diskfun.jl](src/diskfun/diskfun.jl#L177) |
| `@diskfun/grad.m` | `grad` in [src/diskfun/calculus.jl](src/diskfun/calculus.jl#L436) |
| `@diskfun/gradient.m` | `gradient` in [src/diskfun/calculus.jl](src/diskfun/calculus.jl#L418) |
| `@diskfun/harmonic.m` | `diskfun_harmonic` in [src/diskfun/poisson.jl](src/diskfun/poisson.jl#L167) |
| `@diskfun/helmholtz.m` | `diskfun_helmholtz` in [src/diskfun/poisson.jl](src/diskfun/poisson.jl#L47) |
| `@diskfun/horzcat.m` | `hcat` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L735) (inherited)<br>`horzcat` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L732) (inherited) |
| `@diskfun/imag.m` | `imag` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@diskfun/integral.m` | `integral` in [src/diskfun/calculus.jl](src/diskfun/calculus.jl#L136) |
| `@diskfun/integral2.m` | `integral2` in [src/diskfun/calculus.jl](src/diskfun/calculus.jl#L89) |
| `@diskfun/isempty.m` | `isempty` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L11) (inherited) |
| `@diskfun/isequal.m` | `isequal` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L88) (inherited) |
| `@diskfun/isreal.m` | `isreal` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L78) (inherited) |
| `@diskfun/iszero.m` | `iszero` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L102) (inherited) |
| `@diskfun/lap.m` | `lap` in [src/diskfun/calculus.jl](src/diskfun/calculus.jl#L451) |
| `@diskfun/laplacian.m` | `laplacian` in [src/diskfun/calculus.jl](src/diskfun/calculus.jl#L444) |
| `@diskfun/ldivide.m` | `ldivide` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L462) (inherited) |
| `@diskfun/length.m` | `length` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L20) (inherited) |
| `@diskfun/log.m` | `log` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L605) (inherited) |
| `@diskfun/lu.m` | `lu` in [src/diskfun/linalg.jl](src/diskfun/linalg.jl#L213) |
| `@diskfun/max.m` | `max` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L473) (inherited)<br>`maximum` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L505) (inherited) |
| `@diskfun/max2.m` | `max2` in [src/diskfun/linalg.jl](src/diskfun/linalg.jl#L397) |
| `@diskfun/mean.m` | `mean` in [src/diskfun/calculus.jl](src/diskfun/calculus.jl#L170) |
| `@diskfun/mean2.m` | `mean2` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L329) (inherited) |
| `@diskfun/median.m` | `median` in [src/diskfun/calculus.jl](src/diskfun/calculus.jl#L193) |
| `@diskfun/min.m` | `min` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L514) (inherited)<br>`minimum` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L525) (inherited) |
| `@diskfun/min2.m` | `min2` in [src/diskfun/linalg.jl](src/diskfun/linalg.jl#L422) |
| `@diskfun/minandmax2.m` | `minandmax2` in [src/diskfun/linalg.jl](src/diskfun/linalg.jl#L248) |
| `@diskfun/minandmax2est.m` | `minandmax2est` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L563) (inherited) |
| `@diskfun/minus.m` | `minus` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L271) (inherited)<br>`-` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L278) (inherited) |
| `@diskfun/mldivide.m` | `mldivide` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L491) (inherited)<br>`\` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L512) (inherited) |
| `@diskfun/mrdivide.m` | `mrdivide` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L472) (inherited)<br>`/` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L482) (inherited) |
| `@diskfun/mtimes.m` | `mtimes` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L333) (inherited)<br>`*` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L409) (inherited) |
| `@diskfun/norm.m` | `_diskfun_norm` in [src/diskfun/linalg.jl](src/diskfun/linalg.jl#L172)<br>`norm` in [src/diskfun/linalg.jl](src/diskfun/linalg.jl#L167) |
| `@diskfun/normalizePivots.m` | `normalizePivots` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L779) (inherited) |
| `@diskfun/normalizeRowsAndCols.m` | `normalizeRowsAndCols` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L754) (inherited) |
| `@diskfun/partition.m` | `partition` in [src/diskfun/diskfun.jl](src/diskfun/diskfun.jl#L429) |
| `@diskfun/pivots.m` | `pivots` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L668) (inherited) |
| `@diskfun/plus.m` | `plus` in [src/diskfun/arith.jl](src/diskfun/arith.jl#L98)<br>`+` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L275) (inherited) |
| `@diskfun/poisson.m` | `diskfun_poisson` in [src/diskfun/poisson.jl](src/diskfun/poisson.jl#L27) |
| `@diskfun/pol2cartf.m` | `diskfun_pol2cartf` in [src/diskfun/diskfun.jl](src/diskfun/diskfun.jl#L572) |
| `@diskfun/power.m` | `power` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L550) (inherited) |
| `@diskfun/prod.m` | `prod` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L213) (inherited) |
| `@diskfun/projectOntoBMCII.m` | `projectOntoBMCII` in [src/diskfun/diskfun.jl](src/diskfun/diskfun.jl#L258) |
| `@diskfun/qr.m` | `qr` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L100) (inherited) |
| `@diskfun/quad2d.m` | `quad2d` in [src/diskfun/calculus.jl](src/diskfun/calculus.jl#L99) |
| `@diskfun/rank.m` | `rank` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L76) (inherited) |
| `@diskfun/rdivide.m` | `rdivide` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L452) (inherited) |
| `@diskfun/real.m` | `real` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@diskfun/restrict.m` | `restrict` in [src/diskfun/linalg.jl](src/diskfun/linalg.jl#L499) |
| `@diskfun/roots.m` | `roots` in [src/diskfun/linalg.jl](src/diskfun/linalg.jl#L451) |
| `@diskfun/rotate.m` | `rotate` in [src/diskfun/linalg.jl](src/diskfun/linalg.jl#L530) |
| `@diskfun/sample.m` | `sample` in [src/diskfun/diskfun.jl](src/diskfun/diskfun.jl#L127) |
| `@diskfun/sampleTest.m` | `sampleTest` in [src/diskfun/diskfun.jl](src/diskfun/diskfun.jl#L538) |
| `@diskfun/simplify.m` | `simplify` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L540) (inherited) |
| `@diskfun/sin.m` | `sin` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@diskfun/singleSignTest.m` | `singleSignTest` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L644) (inherited) |
| `@diskfun/sinh.m` | `sinh` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@diskfun/size.m` | `size` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L39) (inherited) |
| `@diskfun/sqrt.m` | `sqrt` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L585) (inherited) |
| `@diskfun/squeeze.m` | `squeeze` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L426) (inherited) |
| `@diskfun/std.m` | `std` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L352) (inherited) |
| `@diskfun/std2.m` | `std2` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L341) (inherited) |
| `@diskfun/subsref.m` | `getindex` in [src/diskfun/diskfun.jl](src/diskfun/diskfun.jl#L106)<br>`subsref` in [src/diskfun/diskfun.jl](src/diskfun/diskfun.jl#L108) |
| `@diskfun/sum.m` | `sum` in [src/diskfun/calculus.jl](src/diskfun/calculus.jl#L15) |
| `@diskfun/sum2.m` | `sum2` in [src/diskfun/calculus.jl](src/diskfun/calculus.jl#L57) |
| `@diskfun/surfacearea.m` | `surfacearea` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L429) (inherited) |
| `@diskfun/svd.m` | `svd` in [src/diskfun/linalg.jl](src/diskfun/linalg.jl#L17) |
| `@diskfun/tan.m` | `tan` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@diskfun/tand.m` | `tand` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@diskfun/tanh.m` | `tanh` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@diskfun/times.m` | `times` in [src/diskfun/arith.jl](src/diskfun/arith.jl#L150)<br>`times` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L289) (inherited) |
| `@diskfun/trace.m` | `trace` in [src/diskfun/calculus.jl](src/diskfun/calculus.jl#L251) |
| `@diskfun/transpose.m` | `transpose` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L693) (inherited) |
| `@diskfun/uminus.m` | `uminus` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L715) (inherited)<br>`-` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L720) (inherited) |
| `@diskfun/uplus.m` | `uplus` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L723) (inherited)<br>`+` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L724) (inherited) |
| `@diskfun/vals2coeffs.m` | `diskfun_vals2coeffs` in [src/diskfun/diskfun.jl](src/diskfun/diskfun.jl#L700) |
| `@diskfun/vertcat.m` | `vcat` in [src/diskfun/linalg.jl](src/diskfun/linalg.jl#L622)<br>`vertcat` in [src/diskfun/linalg.jl](src/diskfun/linalg.jl#L606) |
| `@diskfun/vscale.m` | `vscale` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L514) (inherited) |

### @diskfunv

| MATLAB source | Julia counterpart |
| --- | --- |
| `@diskfunv/coeffs2.m` | `coeffs2` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L152) |
| `@diskfunv/coeffs2diskfunv.m` | `diskfunv_coeffs2diskfunv` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L139) |
| `@diskfunv/coeffs2vals.m` | `diskfunv_coeffs2vals` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L171) |
| `@diskfunv/compose.m` | `compose` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L189) |
| `@diskfunv/conj.m` | `conj` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L248) |
| `@diskfunv/cross.m` | `cross` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L273) |
| `@diskfunv/ctranspose.m` | `adjoint` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L603)<br>`ctranspose` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L602) |
| `@diskfunv/curl.m` | `curl` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L288) |
| `@diskfunv/diff.m` | `diff` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L302) |
| `@diskfunv/diffx.m` | `diffx` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L314) |
| `@diskfunv/diffy.m` | `diffy` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L317) |
| `@diskfunv/diskfunv.m` | `DiskFunv` in [src/diskfun/types.jl](src/diskfun/types.jl#L82)<br>`diskfunv` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L39) |
| `@diskfunv/disp.m` | `show` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L916) |
| `@diskfunv/display.m` | `show` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L916) |
| `@diskfunv/div.m` | `div` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L334) |
| `@diskfunv/divergence.m` | `divergence` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L325) |
| `@diskfunv/divgrad.m` | `divgrad` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L341) |
| `@diskfunv/dot.m` | `dot` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L354) |
| `@diskfunv/feval.m` | `feval` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L398) |
| `@diskfunv/get.m` | `get` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L418) |
| `@diskfunv/horzcat.m` | `hcat` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L482)<br>`horzcat` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L479) |
| `@diskfunv/imag.m` | `imag` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L248) |
| `@diskfunv/isempty.m` | `_diskfunv_isempty` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L14)<br>`isempty` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L501) |
| `@diskfunv/jacobian.m` | `jacobian` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L368) |
| `@diskfunv/laplacian.m` | `laplacian` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L384) |
| `@diskfunv/ldivide.m` | `_diskfunv_ldivide` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L824)<br>`ldivide` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L844) |
| `@diskfunv/minandmax2est.m` | `minandmax2est` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L514) |
| `@diskfunv/minus.m` | `-` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L260)<br>`minus` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L661) |
| `@diskfunv/mldivide.m` | `\` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L861)<br>`mldivide` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L852) |
| `@diskfunv/mrdivide.m` | `/` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L877)<br>`mrdivide` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L868) |
| `@diskfunv/mtimes.m` | `*` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L783)<br>`_diskfunv_mtimes` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L718)<br>`mtimes` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L780) |
| `@diskfunv/norm.m` | `norm` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L533) |
| `@diskfunv/plus.m` | `+` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L264)<br>`_diskfunv_plus` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L621)<br>`plus` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L653) |
| `@diskfunv/power.m` | `_diskfunv_power` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L885)<br>`power` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L911) |
| `@diskfunv/rdivide.m` | `_diskfunv_rdivide` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L798)<br>`rdivide` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L815) |
| `@diskfunv/real.m` | `real` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L248) |
| `@diskfunv/roots.m` | `roots` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L546) |
| `@diskfunv/size.m` | `_diskfunv_size` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L577)<br>`size` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L560) |
| `@diskfunv/subsref.m` | `getindex` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L459)<br>`subsref` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L462) |
| `@diskfunv/times.m` | `*` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L783)<br>`_diskfunv_times` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L676)<br>`times` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L708) |
| `@diskfunv/transpose.m` | `transpose` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L591) |
| `@diskfunv/uminus.m` | `-` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L260)<br>`uminus` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L256) |
| `@diskfunv/uplus.m` | `+` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L264)<br>`uplus` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L263) |
| `@diskfunv/vals2coeffs.m` | `diskfunv_vals2coeffs` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L179) |
| `@diskfunv/vscale.m` | `vscale` in [src/diskfun/diskfunv.jl](src/diskfun/diskfunv.jl#L611) |

### @domain

| MATLAB source | Julia counterpart |
| --- | --- |
| `@domain/cumsum.m` | `cumsum` in [src/chebfun/struct/domain.jl](src/chebfun/struct/domain.jl#L249) |
| `@domain/diag.m` | `diag` in [src/chebfun/struct/domain.jl](src/chebfun/struct/domain.jl#L253) |
| `@domain/diff.m` | `diff` in [src/chebfun/struct/domain.jl](src/chebfun/struct/domain.jl#L258) |
| `@domain/domain.m` | `Domain` in [src/chebfun/struct/domain.jl](src/chebfun/struct/domain.jl#L19)<br>`domain` in [src/chebfun/core/domain.jl](src/chebfun/core/domain.jl#L12)<br>`domain` in [src/chebfun/struct/domain.jl](src/chebfun/struct/domain.jl#L41) |
| `@domain/eye.m` | `eye` in [src/chebfun/struct/domain.jl](src/chebfun/struct/domain.jl#L262) |
| `@domain/feval.m` | `feval` in [src/chebfun/struct/domain.jl](src/chebfun/struct/domain.jl#L266) |
| `@domain/fred.m` | `fred` in [src/chebfun/struct/domain.jl](src/chebfun/struct/domain.jl#L270) |
| `@domain/interp1.m` | `interp1` in [src/chebfun/struct/domain.jl](src/chebfun/struct/domain.jl#L147) |
| `@domain/merge.m` | `domain_merge` in [src/chebfun/struct/domain.jl](src/chebfun/struct/domain.jl#L92) |
| `@domain/ode113.m` | `ode113` in [src/chebfun/struct/domain.jl](src/chebfun/struct/domain.jl#L289) |
| `@domain/ode15s.m` | `ode15s` in [src/chebfun/struct/domain.jl](src/chebfun/struct/domain.jl#L297) |
| `@domain/ode45.m` | `ode45` in [src/chebfun/struct/domain.jl](src/chebfun/struct/domain.jl#L305) |
| `@domain/poly.m` | `poly` in [src/chebfun/struct/domain.jl](src/chebfun/struct/domain.jl#L201) |
| `@domain/polyfit.m` | `polyfit` in [src/chebfun/struct/domain.jl](src/chebfun/struct/domain.jl#L162) |
| `@domain/sum.m` | `sum` in [src/chebfun/struct/domain.jl](src/chebfun/struct/domain.jl#L274) |
| `@domain/volt.m` | `volt` in [src/chebfun/struct/domain.jl](src/chebfun/struct/domain.jl#L278) |
| `@domain/zeros.m` | `zeros` in [src/chebfun/struct/domain.jl](src/chebfun/struct/domain.jl#L282) |

### @fun

| MATLAB source | Julia counterpart |
| --- | --- |
| `@fun/detectEdge.m` | `fun_detectEdge` in [src/classicfun/fun.jl](src/classicfun/fun.jl#L79) |
| `@fun/extractBoundaryRoots.m` | `extractBoundaryRoots` in [src/classicfun/fun.jl](src/classicfun/fun.jl#L508) |
| `@fun/fun.m` | `Fun` in [src/types_core.jl](src/types_core.jl#L51) and `fun_constructor` in [src/classicfun/fun.jl](src/classicfun/fun.jl#L50) |
| `@fun/issmooth.m` | `issmooth` in [src/classicfun/fun.jl](src/classicfun/fun.jl#L533) |
| `@fun/isunbnd.m` | `isunbnd` in [src/classicfun/fun.jl](src/classicfun/fun.jl#L536) |
| `@fun/jaccoeffs.m` | `jaccoeffs` in [src/classicfun/fun.jl](src/classicfun/fun.jl#L539) |
| `@fun/legcoeffs.m` | `legcoeffs` in [src/classicfun/fun.jl](src/classicfun/fun.jl#L542) |
| `@fun/merge.m` | `merge` in [src/classicfun/fun.jl](src/classicfun/fun.jl#L420) |
| `@fun/normest.m` | `normest` in [src/classicfun/fun.jl](src/classicfun/fun.jl#L545) |

### @functionalBlock

| MATLAB source | Julia counterpart |
| --- | --- |
| `@functionalBlock/functionalBlock.m` | `FunctionalBlock` in [src/linop/types.jl](src/linop/types.jl#L45)<br>`functionalBlock` in [src/linop/linblock.jl](src/linop/linblock.jl#L37) |

### @linBlock

| MATLAB source | Julia counterpart |
| --- | --- |
| `@linBlock/linBlock.m` | `linBlock` in [src/linop/linblock.jl](src/linop/linblock.jl#L49) |

### @linop

| MATLAB source | Julia counterpart |
| --- | --- |
| `@linop/addConstraint.m` | `addConstraint` in [src/linop/linop.jl](src/linop/linop.jl#L92) |
| `@linop/addContinuity.m` | `addContinuity` in [src/linop/linop.jl](src/linop/linop.jl#L121) |
| `@linop/addbc.m` | `addbc` in [src/linop/linop.jl](src/linop/linop.jl#L81) |
| `@linop/cat.m` | `cat` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L782) |
| `@linop/deriveContinuity.m` | `deriveContinuity` in [src/linop/linop.jl](src/linop/linop.jl#L146) |
| `@linop/disp.m` | `disp` in [src/linop/linop.jl](src/linop/linop.jl#L317)<br>`show` in [src/linop/linop.jl](src/linop/linop.jl#L305) |
| `@linop/display.m` | `show` in [src/linop/linop.jl](src/linop/linop.jl#L305) |
| `@linop/eigs.m` | `eigs` in [src/linop/eigs.jl](src/linop/eigs.jl#L22) |
| `@linop/expm.m` | `expm` in [src/linop/eigs.jl](src/linop/eigs.jl#L505) |
| `@linop/feval.m` | `feval` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L407)<br>`feval` in [src/linop/linop.jl](src/linop/linop.jl#L264) |
| `@linop/fitBCs.m` | `fitBCs` in [src/linop/linop.jl](src/linop/linop.jl#L332) |
| `@linop/getProjOrder.m` | `getProjOrder` in [src/linop/linop.jl](src/linop/linop.jl#L229) |
| `@linop/gmres.m` | `gmres` in [src/linop/eigs.jl](src/linop/eigs.jl#L913) |
| `@linop/horzcat.m` | `hcat` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L760)<br>`horzcat` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L697) |
| `@linop/linop.m` | `LinOp` in [src/linop/types.jl](src/linop/types.jl#L124)<br>`linop` in [src/linop/linop.jl](src/linop/linop.jl#L25) |
| `@linop/linopAdjoint.m` | `linopAdjoint` in [src/linop/linopadjoint.jl](src/linop/linopadjoint.jl#L23) |
| `@linop/linsolve.m` | `linsolve` in [src/linop/linop.jl](src/linop/linop.jl#L530) |
| `@linop/mldivide.m` | `\` in [src/linop/linop.jl](src/linop/linop.jl#L704)<br>`_linop_mldivide` in [src/linop/linop.jl](src/linop/linop.jl#L466)<br>`mldivide` in [src/linop/linop.jl](src/linop/linop.jl#L703) |
| `@linop/mpower.m` | `^` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L1028)<br>`^` in [src/linop/linop.jl](src/linop/linop.jl#L240)<br>`mpower` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L1016)<br>`mpower` in [src/linop/linop.jl](src/linop/linop.jl#L239) |
| `@linop/null.m` | `null` in [src/linop/eigs.jl](src/linop/eigs.jl#L605) |
| `@linop/polyeigs.m` | `polyeigs` in [src/linop/eigs.jl](src/linop/eigs.jl#L859) |
| `@linop/subsref.m` | `A(args...)` in [src/linop/linop.jl](src/linop/linop.jl#L249) and inherited ChebMatrix property and indexing methods in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl) |
| `@linop/svds.m` | `svds` in [src/linop/eigs.jl](src/linop/eigs.jl#L725) |
| `@linop/vertcat.m` | `vcat` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L761)<br>`vertcat` in [src/linop/chebmatrix.jl](src/linop/chebmatrix.jl#L699) |
| `@linop/wronskian.m` | `wronskian` in [src/linop/eigs.jl](src/linop/eigs.jl#L876) |

### @linopConstraint

| MATLAB source | Julia counterpart |
| --- | --- |
| `@linopConstraint/linopConstraint.m` | `LinopConstraint` in [src/linop/types.jl](src/linop/types.jl#L111)<br>`linopConstraint` in [src/linop/linopconstraint.jl](src/linop/linopconstraint.jl#L12) |

### @mapping

| MATLAB source | Julia counterpart |
| --- | --- |
| `@mapping/mapping.m` | `mapping` in [src/classicfun/mapping.jl](src/classicfun/mapping.jl#L18) |

### @onefun

| MATLAB source | Julia counterpart |
| --- | --- |
| `@onefun/lval.m` | `lval` in [src/classicfun/onefun.jl](src/classicfun/onefun.jl#L34) |
| `@onefun/onefun.m` | `OneFun` in [src/types_core.jl](src/types_core.jl#L13) and `onefun_constructor` in [src/classicfun/onefun.jl](src/classicfun/onefun.jl) |
| `@onefun/rval.m` | `rval` in [src/classicfun/onefun.jl](src/classicfun/onefun.jl#L37) |

### @opDiscretization

| MATLAB source | Julia counterpart |
| --- | --- |
| `@opDiscretization/extractBlock.m` | `extractBlock` in [src/linop/opdiscretization.jl](src/linop/opdiscretization.jl#L103) |
| `@opDiscretization/getConstraints.m` | `getConstraints` in [src/linop/opdiscretization.jl](src/linop/opdiscretization.jl#L127) |
| `@opDiscretization/getDimAdjust.m` | `opDiscretization_getDimAdjust` in [src/linop/opdiscretization.jl](src/linop/opdiscretization.jl#L157) |
| `@opDiscretization/getProjOrder.m` | `opDiscretization_getProjOrder` in [src/linop/opdiscretization.jl](src/linop/opdiscretization.jl#L173) |
| `@opDiscretization/mat2fun.m` | `mat2fun` in [src/linop/opdiscretization.jl](src/linop/opdiscretization.jl#L192) |
| `@opDiscretization/mat2poly.m` | `mat2poly` in [src/linop/opdiscretization.jl](src/linop/opdiscretization.jl#L223) |
| `@opDiscretization/matrix.m` | `matrix` in [src/linop/opdiscretization.jl](src/linop/opdiscretization.jl#L250) |
| `@opDiscretization/merge.m` | `merge` in [src/linop/opdiscretization.jl](src/linop/opdiscretization.jl#L291) |
| `@opDiscretization/opDiscretization.m` | `OpDiscretization` in [src/linop/types.jl](src/linop/types.jl#L141) and common methods in [src/linop/opdiscretization.jl](src/linop/opdiscretization.jl) |
| `@opDiscretization/partition.m` | `partition` in [src/linop/opdiscretization.jl](src/linop/opdiscretization.jl#L337) |
| `@opDiscretization/testConvergence.m` | `testConvergence` in [src/linop/opdiscretization.jl](src/linop/opdiscretization.jl#L359) |
| `@opDiscretization/whichInterval.m` | `whichInterval` in [src/linop/opdiscretization.jl](src/linop/opdiscretization.jl#L400) |

### @operatorBlock

| MATLAB source | Julia counterpart |
| --- | --- |
| `@operatorBlock/operatorBlock.m` | `OperatorBlock` in [src/linop/types.jl](src/linop/types.jl#L30)<br>`operatorBlock` in [src/linop/linblock.jl](src/linop/linblock.jl#L25) |

### @separableApprox

| MATLAB source | Julia counterpart |
| --- | --- |
| `@separableApprox/abs.m` | `abs` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L566) |
| `@separableApprox/biharm.m` | `biharm` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L300) |
| `@separableApprox/biharmonic.m` | `biharmonic` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L296) |
| `@separableApprox/cdr.m` | `cdr` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L145) |
| `@separableApprox/chebcoeffs2.m` | `chebcoeffs2` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L71) |
| `@separableApprox/chol.m` | `chol` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L192) |
| `@separableApprox/complex.m` | `complex` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L637) |
| `@separableApprox/conj.m` | `conj` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) |
| `@separableApprox/cos.m` | `cos` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) |
| `@separableApprox/cosh.m` | `cosh` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) |
| `@separableApprox/ctranspose.m` | `adjoint` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L712)<br>`ctranspose` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L711) |
| `@separableApprox/cumprod.m` | `cumprod` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L204) |
| `@separableApprox/cumsum.m` | `cumsum` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L167) |
| `@separableApprox/cumsum2.m` | `cumsum2` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L189) |
| `@separableApprox/dblquad.m` | `dblquad` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L159) |
| `@separableApprox/diag.m` | `diag` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L399) |
| `@separableApprox/diff.m` | `diff` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L229) |
| `@separableApprox/domainCheck.m` | `domainCheck` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L51) |
| `@separableApprox/domainarea.m` | `domainarea` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L67) |
| `@separableApprox/end.m` | `lastindex` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L468) |
| `@separableApprox/exp.m` | `exp` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) |
| `@separableApprox/feval.m` | `feval` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L192) |
| `@separableApprox/fevalm.m` | `fevalm` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L335) |
| `@separableApprox/flipdim.m` | `flipdim` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L404) |
| `@separableApprox/fliplr.m` | `fliplr` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L376) |
| `@separableApprox/flipud.m` | `flipud` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L390) |
| `@separableApprox/grad.m` | `grad` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L277) |
| `@separableApprox/gradient.m` | `gradient` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L261) |
| `@separableApprox/horzcat.m` | `hcat` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L735)<br>`horzcat` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L732) |
| `@separableApprox/imag.m` | `imag` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) |
| `@separableApprox/integral.m` | `integral` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L121) |
| `@separableApprox/integral2.m` | `integral2` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L56) |
| `@separableApprox/isempty.m` | `isempty` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L11) |
| `@separableApprox/isequal.m` | `isequal` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L88) |
| `@separableApprox/isreal.m` | `isreal` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L78) |
| `@separableApprox/iszero.m` | `iszero` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L102) |
| `@separableApprox/lap.m` | `lap` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L288) |
| `@separableApprox/laplacian.m` | `laplacian` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L285) |
| `@separableApprox/ldivide.m` | `ldivide` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L462) |
| `@separableApprox/length.m` | `length` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L20) |
| `@separableApprox/log.m` | `log` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L605) |
| `@separableApprox/lu.m` | `lu` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L140) |
| `@separableApprox/max.m` | `max` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L473)<br>`maximum` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L505) |
| `@separableApprox/max2.m` | `max2` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L534) |
| `@separableApprox/mean.m` | `mean` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L309) |
| `@separableApprox/mean2.m` | `mean2` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L329) |
| `@separableApprox/median.m` | `median` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L379) |
| `@separableApprox/min.m` | `min` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L514)<br>`minimum` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L525) |
| `@separableApprox/min2.m` | `min2` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L549) |
| `@separableApprox/minandmax2.m` | `minandmax2` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L589) |
| `@separableApprox/minandmax2est.m` | `minandmax2est` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L563) |
| `@separableApprox/minus.m` | `minus` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L271)<br>`-` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L278) |
| `@separableApprox/mldivide.m` | `mldivide` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L491)<br>`\` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L512) |
| `@separableApprox/mrdivide.m` | `mrdivide` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L472)<br>`/` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L482) |
| `@separableApprox/mtimes.m` | `mtimes` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L333)<br>`*` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L409) |
| `@separableApprox/norm.m` | `norm` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L268) |
| `@separableApprox/normalizePivots.m` | `normalizePivots` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L779) |
| `@separableApprox/normalizeRowsAndCols.m` | `normalizeRowsAndCols` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L754) |
| `@separableApprox/pivots.m` | `pivots` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L668) |
| `@separableApprox/plus.m` | `plus` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L158)<br>`+` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L275) |
| `@separableApprox/power.m` | `power` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L550) |
| `@separableApprox/prod.m` | `prod` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L213) |
| `@separableApprox/qr.m` | `qr` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L100) |
| `@separableApprox/quad2d.m` | `quad2d` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L142) |
| `@separableApprox/rank.m` | `rank` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L76) |
| `@separableApprox/rdivide.m` | `rdivide` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L452) |
| `@separableApprox/real.m` | `real` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) |
| `@separableApprox/restrict.m` | `restrict` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L330) |
| `@separableApprox/roots.m` | `roots` in [src/chebfun2/roots.jl](src/chebfun2/roots.jl#L21) |
| `@separableApprox/sampleTest.m` | `sampleTest` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L586) |
| `@separableApprox/separableApprox.m` | `SeparableApprox` in [src/chebfun2/types.jl](src/chebfun2/types.jl#L21) and common methods in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl) |
| `@separableApprox/simplify.m` | `simplify` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L540) |
| `@separableApprox/sin.m` | `sin` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) |
| `@separableApprox/singleSignTest.m` | `singleSignTest` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L644) |
| `@separableApprox/sinh.m` | `sinh` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) |
| `@separableApprox/size.m` | `size` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L39) |
| `@separableApprox/sqrt.m` | `sqrt` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L585) |
| `@separableApprox/squeeze.m` | `squeeze` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L426) |
| `@separableApprox/std.m` | `std` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L352) |
| `@separableApprox/std2.m` | `std2` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L341) |
| `@separableApprox/subsref.m` | `getindex` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L481)<br>`subsref` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L422) |
| `@separableApprox/sum.m` | `sum` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L15) |
| `@separableApprox/sum2.m` | `sum2` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L111) |
| `@separableApprox/surfacearea.m` | `surfacearea` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L429) |
| `@separableApprox/svd.m` | `svd` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L15) |
| `@separableApprox/tan.m` | `tan` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) |
| `@separableApprox/tand.m` | `tand` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) |
| `@separableApprox/tanh.m` | `tanh` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) |
| `@separableApprox/times.m` | `times` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L289) |
| `@separableApprox/trace.m` | `trace` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L418) |
| `@separableApprox/transpose.m` | `transpose` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L693) |
| `@separableApprox/uminus.m` | `uminus` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L715)<br>`-` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L720) |
| `@separableApprox/uplus.m` | `uplus` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L723)<br>`+` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L724) |
| `@separableApprox/vertcat.m` | `vertcat` in [src/chebfun2/chebfun2v.jl](src/chebfun2/chebfun2v.jl#L126)<br>`vcat` in [src/chebfun2/chebfun2v.jl](src/chebfun2/chebfun2v.jl#L153) |
| `@separableApprox/vscale.m` | `vscale` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L514) |

### @singfun

| MATLAB source | Julia counterpart |
| --- | --- |
| `@singfun/abs.m` | `abs` in [src/singfun/misc.jl](src/singfun/misc.jl#L46) |
| `@singfun/and.m` | `&` in [src/singfun/misc.jl](src/singfun/misc.jl#L185)<br>`and` in [src/singfun/misc.jl](src/singfun/misc.jl#L182) |
| `@singfun/any.m` | `any` in [src/singfun/misc.jl](src/singfun/misc.jl#L199) |
| `@singfun/cancelExponents.m` | `cancelExponents` in [src/singfun/exponents.jl](src/singfun/exponents.jl#L12) |
| `@singfun/cell2mat.m` | `cell2mat` in [src/singfun/misc.jl](src/singfun/misc.jl#L96) |
| `@singfun/chebcoeffs.m` | `chebcoeffs` in [src/singfun/coeffs.jl](src/singfun/coeffs.jl#L12) |
| `@singfun/compose.m` | `_singfun_compose` in [src/singfun/roots.jl](src/singfun/roots.jl#L243)<br>`compose` in [src/singfun/roots.jl](src/singfun/roots.jl#L276) |
| `@singfun/conj.m` | `conj` in [src/singfun/misc.jl](src/singfun/misc.jl#L69) |
| `@singfun/constructSmoothPart.m` | `singfun_constructSmoothPart` in [src/singfun/singfun.jl](src/singfun/singfun.jl#L162) |
| `@singfun/ctranspose.m` | `adjoint` in [src/singfun/misc.jl](src/singfun/misc.jl#L77) |
| `@singfun/cumsum.m` | `cumsum` in [src/singfun/calculus.jl](src/singfun/calculus.jl#L137) |
| `@singfun/diff.m` | `diff` in [src/singfun/calculus.jl](src/singfun/calculus.jl#L296) |
| `@singfun/dispData.m` | `dispData` in [src/singfun/misc.jl](src/singfun/misc.jl#L85) |
| `@singfun/extractBoundaryRoots.m` | `extractBoundaryRoots` in [src/singfun/exponents.jl](src/singfun/exponents.jl#L74) |
| `@singfun/extractColumns.m` | `extractColumns` in [src/singfun/misc.jl](src/singfun/misc.jl#L88) |
| `@singfun/feval.m` | `feval` in [src/singfun/roots.jl](src/singfun/roots.jl#L11) |
| `@singfun/findPoleOrder.m` | `singfun_findPoleOrder` in [src/singfun/singfun.jl](src/singfun/singfun.jl#L204) |
| `@singfun/findSingExponents.m` | `singfun_findSingExponents` in [src/singfun/singfun.jl](src/singfun/singfun.jl#L176) |
| `@singfun/findSingOrder.m` | `singfun_findSingOrder` in [src/singfun/singfun.jl](src/singfun/singfun.jl#L256) |
| `@singfun/fix.m` | `fix` in [src/singfun/misc.jl](src/singfun/misc.jl#L103) |
| `@singfun/fliplr.m` | `fliplr` in [src/singfun/misc.jl](src/singfun/misc.jl#L109) |
| `@singfun/flipud.m` | `flipud` in [src/singfun/misc.jl](src/singfun/misc.jl#L112) |
| `@singfun/floor.m` | `floor` in [src/singfun/misc.jl](src/singfun/misc.jl#L106) |
| `@singfun/fracInt.m` | `fracInt` in [src/singfun/calculus.jl](src/singfun/calculus.jl#L345) |
| `@singfun/get.m` | `get` in [src/singfun/misc.jl](src/singfun/misc.jl#L24) |
| `@singfun/imag.m` | `imag` in [src/singfun/misc.jl](src/singfun/misc.jl#L61) |
| `@singfun/innerProduct.m` | `_singfun_innerProduct` in [src/singfun/calculus.jl](src/singfun/calculus.jl#L372)<br>`innerProduct` in [src/singfun/calculus.jl](src/singfun/calculus.jl#L390) |
| `@singfun/isdecay.m` | `isdecay` in [src/singfun/misc.jl](src/singfun/misc.jl#L125) |
| `@singfun/isempty.m` | `isempty` in [src/singfun/misc.jl](src/singfun/misc.jl#L9) |
| `@singfun/isequal.m` | `_singfun_isequal` in [src/singfun/misc.jl](src/singfun/misc.jl#L137)<br>`isequal` in [src/singfun/misc.jl](src/singfun/misc.jl#L149) |
| `@singfun/isfinite.m` | `isfinite` in [src/singfun/misc.jl](src/singfun/misc.jl#L154) |
| `@singfun/isinf.m` | `isinf` in [src/singfun/misc.jl](src/singfun/misc.jl#L160) |
| `@singfun/isnan.m` | `isnan` in [src/singfun/misc.jl](src/singfun/misc.jl#L163) |
| `@singfun/isreal.m` | `isreal` in [src/singfun/misc.jl](src/singfun/misc.jl#L166) |
| `@singfun/issmooth.m` | `issmooth` in [src/singfun/singfun.jl](src/singfun/singfun.jl#L359) |
| `@singfun/iszero.m` | `iszero` in [src/singfun/misc.jl](src/singfun/misc.jl#L169) |
| `@singfun/jaccoeffs.m` | `jaccoeffs` in [src/singfun/coeffs.jl](src/singfun/coeffs.jl#L89) |
| `@singfun/ldivide.m` | `ldivide` in [src/singfun/arith.jl](src/singfun/arith.jl#L307) |
| `@singfun/legcoeffs.m` | `legcoeffs` in [src/singfun/coeffs.jl](src/singfun/coeffs.jl#L84) |
| `@singfun/length.m` | `length` in [src/singfun/misc.jl](src/singfun/misc.jl#L12) |
| `@singfun/logical.m` | `logical` in [src/singfun/misc.jl](src/singfun/misc.jl#L175) |
| `@singfun/make.m` | `make` in [src/singfun/singfun.jl](src/singfun/singfun.jl#L315) |
| `@singfun/mat2cell.m` | `mat2cell` in [src/singfun/misc.jl](src/singfun/misc.jl#L100) |
| `@singfun/max.m` | `findmax` in [src/singfun/roots.jl](src/singfun/roots.jl#L152)<br>`maximum` in [src/singfun/roots.jl](src/singfun/roots.jl#L156) |
| `@singfun/min.m` | `findmin` in [src/singfun/roots.jl](src/singfun/roots.jl#L163)<br>`minimum` in [src/singfun/roots.jl](src/singfun/roots.jl#L167) |
| `@singfun/minandmax.m` | `minandmax` in [src/singfun/roots.jl](src/singfun/roots.jl#L75) |
| `@singfun/minus.m` | `-` in [src/singfun/arith.jl](src/singfun/arith.jl#L133)<br>`minus` in [src/singfun/arith.jl](src/singfun/arith.jl#L132) |
| `@singfun/mldivide.m` | `\` in [src/singfun/arith.jl](src/singfun/arith.jl#L313)<br>`mldivide` in [src/singfun/arith.jl](src/singfun/arith.jl#L311) |
| `@singfun/mrdivide.m` | `/` in [src/singfun/arith.jl](src/singfun/arith.jl#L312)<br>`mrdivide` in [src/singfun/arith.jl](src/singfun/arith.jl#L309) |
| `@singfun/mtimes.m` | `*` in [src/singfun/arith.jl](src/singfun/arith.jl#L232)<br>`mtimes` in [src/singfun/arith.jl](src/singfun/arith.jl#L206) |
| `@singfun/normest.m` | `normest` in [src/singfun/misc.jl](src/singfun/misc.jl#L172) |
| `@singfun/not.m` | `!` in [src/singfun/misc.jl](src/singfun/misc.jl#L179)<br>`not` in [src/singfun/misc.jl](src/singfun/misc.jl#L178) |
| `@singfun/or.m` | `or` in [src/singfun/misc.jl](src/singfun/misc.jl#L184)<br>`|` in [src/singfun/misc.jl](src/singfun/misc.jl#L186) |
| `@singfun/plus.m` | `+` in [src/singfun/arith.jl](src/singfun/arith.jl#L122)<br>`_singfun_plus` in [src/singfun/arith.jl](src/singfun/arith.jl#L20)<br>`plus` in [src/singfun/arith.jl](src/singfun/arith.jl#L121) |
| `@singfun/poly.m` | `poly` in [src/singfun/misc.jl](src/singfun/misc.jl#L202) |
| `@singfun/power.m` | `power` in [src/singfun/arith.jl](src/singfun/arith.jl#L336) |
| `@singfun/qr.m` | `qr` in [src/singfun/calculus.jl](src/singfun/calculus.jl#L402) |
| `@singfun/rdivide.m` | `_singfun_rdivide` in [src/singfun/arith.jl](src/singfun/arith.jl#L247)<br>`rdivide` in [src/singfun/arith.jl](src/singfun/arith.jl#L305) |
| `@singfun/real.m` | `real` in [src/singfun/misc.jl](src/singfun/misc.jl#L53) |
| `@singfun/replaceBoundaryRoots.m` | `replaceBoundaryRoots` in [src/singfun/exponents.jl](src/singfun/exponents.jl#L88) |
| `@singfun/restrict.m` | `restrict` in [src/singfun/roots.jl](src/singfun/roots.jl#L177) |
| `@singfun/roots.m` | `roots` in [src/singfun/roots.jl](src/singfun/roots.jl#L31) |
| `@singfun/sample.m` | `sample` in [src/singfun/misc.jl](src/singfun/misc.jl#L229) |
| `@singfun/sign.m` | `sign` in [src/singfun/misc.jl](src/singfun/misc.jl#L210) |
| `@singfun/simplify.m` | `simplify` in [src/singfun/exponents.jl](src/singfun/exponents.jl#L111) |
| `@singfun/simplifyExponents.m` | `simplifyExponents` in [src/singfun/exponents.jl](src/singfun/exponents.jl#L38) |
| `@singfun/singFun2SmoothFun.m` | `singFun2SmoothFun` in [src/singfun/singfun.jl](src/singfun/singfun.jl#L350) |
| `@singfun/singfun.m` | `SingFun` in [src/singfun/singfun.jl](src/singfun/singfun.jl#L20)<br>`singfun` in [src/singfun/singfun.jl](src/singfun/singfun.jl#L42) |
| `@singfun/size.m` | `size` in [src/singfun/misc.jl](src/singfun/misc.jl#L15) |
| `@singfun/smoothFun2SingFun.m` | `singfun_smoothFun2SingFun` in [src/singfun/singfun.jl](src/singfun/singfun.jl#L324) |
| `@singfun/sum.m` | `sum` in [src/singfun/calculus.jl](src/singfun/calculus.jl#L62) |
| `@singfun/times.m` | `*` in [src/singfun/arith.jl](src/singfun/arith.jl#L232)<br>`_singfun_times` in [src/singfun/arith.jl](src/singfun/arith.jl#L161)<br>`times` in [src/singfun/arith.jl](src/singfun/arith.jl#L193) |
| `@singfun/transpose.m` | `transpose` in [src/singfun/misc.jl](src/singfun/misc.jl#L81) |
| `@singfun/uminus.m` | `-` in [src/singfun/arith.jl](src/singfun/arith.jl#L133)<br>`uminus` in [src/singfun/arith.jl](src/singfun/arith.jl#L143) |
| `@singfun/uplus.m` | `+` in [src/singfun/arith.jl](src/singfun/arith.jl#L122)<br>`uplus` in [src/singfun/arith.jl](src/singfun/arith.jl#L151) |
| `@singfun/zeroSingFun.m` | `singfun_zeroSingFun` in [src/singfun/singfun.jl](src/singfun/singfun.jl#L337) |

### @smoothfun

| MATLAB source | Julia counterpart |
| --- | --- |
| `@smoothfun/smoothfun.m` | `SmoothFun` in [src/types_core.jl](src/types_core.jl#L14) and `smoothfun_constructor` in [src/classicfun/onefun.jl](src/classicfun/onefun.jl#L48) |

### @spherefun

| MATLAB source | Julia counterpart |
| --- | --- |
| `@spherefun/BMCsvd.m` | `BMCsvd` in [src/spherefun/calculus.jl](src/spherefun/calculus.jl#L450) |
| `@spherefun/abs.m` | `abs` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L566) (inherited) |
| `@spherefun/biharm.m` | `biharm` in [src/spherefun/calculus.jl](src/spherefun/calculus.jl#L272) |
| `@spherefun/biharmonic.m` | `biharmonic` in [src/spherefun/calculus.jl](src/spherefun/calculus.jl#L275) |
| `@spherefun/cdr.m` | `cdr` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L145) (inherited) |
| `@spherefun/chebcoeffs2.m` | `chebcoeffs2` in [src/chebfun2/chebfun2.jl](src/chebfun2/chebfun2.jl#L71) (inherited) |
| `@spherefun/chol.m` | `chol` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L192) (inherited) |
| `@spherefun/coeffs2.m` | `coeffs2` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L272) |
| `@spherefun/coeffs2spherefun.m` | `spherefun_coeffs2spherefun` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L361) |
| `@spherefun/coeffs2vals.m` | `coeffs2vals` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L325)<br>`spherefun_coeffs2vals` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L308) |
| `@spherefun/combine.m` | `combine` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L704) |
| `@spherefun/complex.m` | `complex` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L797) |
| `@spherefun/compose.m` | `compose` in [src/spherefun/arith.jl](src/spherefun/arith.jl#L174) |
| `@spherefun/conj.m` | `conj` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L809) |
| `@spherefun/constructor.m` | `_spherefun_constructor` in [src/spherefun/constructor.jl](src/spherefun/constructor.jl#L65) |
| `@spherefun/cos.m` | `cos` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@spherefun/cosh.m` | `cosh` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@spherefun/ctranspose.m` | `adjoint` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L712) (inherited)<br>`ctranspose` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L711) (inherited) |
| `@spherefun/cumprod.m` | `cumprod` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L780) |
| `@spherefun/cumsum.m` | `cumsum` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L770) |
| `@spherefun/cumsum2.m` | `cumsum2` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L775) |
| `@spherefun/curl.m` | `curl` in [src/spherefun/calculus.jl](src/spherefun/calculus.jl#L303) |
| `@spherefun/dblquad.m` | `dblquad` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L159) (inherited) |
| `@spherefun/diag.m` | `diag` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L399) (inherited) |
| `@spherefun/diff.m` | `diff` in [src/spherefun/calculus.jl](src/spherefun/calculus.jl#L120) |
| `@spherefun/disp.m` | `disp` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L763)<br>`show` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L750) |
| `@spherefun/display.m` | `show` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L750) |
| `@spherefun/domainCheck.m` | `domainCheck` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L51) (inherited) |
| `@spherefun/domainarea.m` | `domainarea` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L71) |
| `@spherefun/exp.m` | `exp` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@spherefun/extractPole.m` | `extractPole` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L630) |
| `@spherefun/fastSphereEval.m` | `fastSphereEval` in [src/spherefun/solvers.jl](src/spherefun/solvers.jl#L354) |
| `@spherefun/feval.m` | `feval` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L86) |
| `@spherefun/fevalm.m` | `fevalm` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L335) (inherited) |
| `@spherefun/flipdim.m` | `flipdim` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L404) (inherited) |
| `@spherefun/fliplr.m` | `fliplr` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L376) (inherited) |
| `@spherefun/flipud.m` | `flipud` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L390) (inherited) |
| `@spherefun/gaussfilt.m` | `gaussfilt` in [src/spherefun/solvers.jl](src/spherefun/solvers.jl#L222) |
| `@spherefun/get.m` | `get` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L16) |
| `@spherefun/grad.m` | `grad` in [src/spherefun/calculus.jl](src/spherefun/calculus.jl#L295) |
| `@spherefun/gradient.m` | `gradient` in [src/spherefun/calculus.jl](src/spherefun/calculus.jl#L283) |
| `@spherefun/helmholtz.m` | `spherefun_helmholtz` in [src/spherefun/solvers.jl](src/spherefun/solvers.jl#L114) |
| `@spherefun/horzcat.m` | `hcat` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L735) (inherited)<br>`horzcat` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L732) (inherited) |
| `@spherefun/imag.m` | `imag` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@spherefun/integral.m` | `integral` in [src/spherefun/calculus.jl](src/spherefun/calculus.jl#L88) |
| `@spherefun/integral2.m` | `integral2` in [src/spherefun/calculus.jl](src/spherefun/calculus.jl#L85) |
| `@spherefun/iscolat.m` | `iscolat` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L50) |
| `@spherefun/isempty.m` | `isempty` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L11) (inherited) |
| `@spherefun/isequal.m` | `isequal` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L88) (inherited) |
| `@spherefun/isreal.m` | `isreal` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L78) (inherited) |
| `@spherefun/iszero.m` | `iszero` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L102) (inherited) |
| `@spherefun/lap.m` | `lap` in [src/spherefun/calculus.jl](src/spherefun/calculus.jl#L269) |
| `@spherefun/laplacian.m` | `laplacian` in [src/spherefun/calculus.jl](src/spherefun/calculus.jl#L249) |
| `@spherefun/ldivide.m` | `ldivide` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L462) (inherited) |
| `@spherefun/length.m` | `length` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L20) (inherited) |
| `@spherefun/log.m` | `log` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L605) (inherited) |
| `@spherefun/lu.m` | `lu` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L787) |
| `@spherefun/max.m` | `max` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L473) (inherited)<br>`maximum` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L505) (inherited) |
| `@spherefun/max2.m` | `max2` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L534) (inherited) |
| `@spherefun/mean.m` | `mean` in [src/spherefun/calculus.jl](src/spherefun/calculus.jl#L96) |
| `@spherefun/mean2.m` | `mean2` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L329) (inherited) |
| `@spherefun/median.m` | `median` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L379) (inherited) |
| `@spherefun/min.m` | `min` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L514) (inherited)<br>`minimum` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L525) (inherited) |
| `@spherefun/min2.m` | `min2` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L549) (inherited) |
| `@spherefun/minandmax2.m` | `minandmax2` in [src/spherefun/calculus.jl](src/spherefun/calculus.jl#L530) |
| `@spherefun/minandmax2est.m` | `minandmax2est` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L563) (inherited) |
| `@spherefun/minus.m` | `minus` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L271) (inherited)<br>`-` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L278) (inherited) |
| `@spherefun/mldivide.m` | `mldivide` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L491) (inherited)<br>`\` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L512) (inherited) |
| `@spherefun/mrdivide.m` | `mrdivide` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L472) (inherited)<br>`/` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L482) (inherited) |
| `@spherefun/mtimes.m` | `mtimes` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L333) (inherited)<br>`*` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L409) (inherited) |
| `@spherefun/norm.m` | `_spherefun_norm` in [src/spherefun/calculus.jl](src/spherefun/calculus.jl#L339)<br>`norm` in [src/spherefun/calculus.jl](src/spherefun/calculus.jl#L334) |
| `@spherefun/normalizePivots.m` | `normalizePivots` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L779) (inherited) |
| `@spherefun/normalizeRowsAndCols.m` | `normalizeRowsAndCols` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L754) (inherited) |
| `@spherefun/partition.m` | `partition` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L664) |
| `@spherefun/pivots.m` | `pivots` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L668) (inherited) |
| `@spherefun/plus.m` | `plus` in [src/spherefun/arith.jl](src/spherefun/arith.jl#L17)<br>`+` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L275) (inherited) |
| `@spherefun/poisson.m` | `spherefun_poisson` in [src/spherefun/solvers.jl](src/spherefun/solvers.jl#L21) |
| `@spherefun/power.m` | `power` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L550) (inherited) |
| `@spherefun/prod.m` | `prod` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L213) (inherited) |
| `@spherefun/projectOntoBMCI.m` | `projectOntoBMCI` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L483) |
| `@spherefun/qr.m` | `qr` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L100) (inherited) |
| `@spherefun/quad2d.m` | `quad2d` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L142) (inherited) |
| `@spherefun/rank.m` | `rank` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L76) (inherited) |
| `@spherefun/rdivide.m` | `rdivide` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L452) (inherited) |
| `@spherefun/real.m` | `real` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@spherefun/restrict.m` | `restrict` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L792) |
| `@spherefun/roots.m` | `roots` in [src/spherefun/solvers.jl](src/spherefun/solvers.jl#L501) |
| `@spherefun/rotate.m` | `rotate` in [src/spherefun/solvers.jl](src/spherefun/solvers.jl#L298) |
| `@spherefun/sample.m` | `sample` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L192) |
| `@spherefun/sampleTest.m` | `sampleTest` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L232) |
| `@spherefun/simplify.m` | `simplify` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L540) (inherited) |
| `@spherefun/sin.m` | `sin` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@spherefun/singleSignTest.m` | `singleSignTest` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L644) (inherited) |
| `@spherefun/sinh.m` | `sinh` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@spherefun/size.m` | `size` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L39) (inherited) |
| `@spherefun/spherefun.m` | `SphereFun` in [src/spherefun/constructor.jl](src/spherefun/constructor.jl#L41)<br>`SphereFun` in [src/spherefun/types.jl](src/spherefun/types.jl#L33)<br>`spherefun` in [src/spherefun/constructor.jl](src/spherefun/constructor.jl#L33) |
| `@spherefun/sphf2cartf.m` | `spherefun_sphf2cartf` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L398) |
| `@spherefun/sphharm.m` | `spherefun_sphharm` in [src/spherefun/solvers.jl](src/spherefun/solvers.jl#L238) |
| `@spherefun/sqrt.m` | `sqrt` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L585) (inherited) |
| `@spherefun/squeeze.m` | `squeeze` in [src/chebfun2/linalg.jl](src/chebfun2/linalg.jl#L426) (inherited) |
| `@spherefun/std.m` | `std` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L352) (inherited) |
| `@spherefun/std2.m` | `std2` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L341) (inherited) |
| `@spherefun/subsref.m` | `getindex` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L177) |
| `@spherefun/sum.m` | `sum` in [src/spherefun/calculus.jl](src/spherefun/calculus.jl#L14) |
| `@spherefun/sum2.m` | `sum2` in [src/spherefun/calculus.jl](src/spherefun/calculus.jl#L59) |
| `@spherefun/surfacearea.m` | `surfacearea` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L429) (inherited) |
| `@spherefun/svd.m` | `svd` in [src/spherefun/calculus.jl](src/spherefun/calculus.jl#L385) |
| `@spherefun/tan.m` | `tan` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@spherefun/tand.m` | `tand` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@spherefun/tanh.m` | `tanh` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L624) (inherited) |
| `@spherefun/times.m` | `times` in [src/spherefun/arith.jl](src/spherefun/arith.jl#L141)<br>`times` in [src/chebfun2/arith.jl](src/chebfun2/arith.jl#L289) (inherited) |
| `@spherefun/trace.m` | `trace` in [src/chebfun2/calculus.jl](src/chebfun2/calculus.jl#L418) (inherited) |
| `@spherefun/transpose.m` | `transpose` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L693) (inherited) |
| `@spherefun/uminus.m` | `uminus` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L715) (inherited)<br>`-` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L720) (inherited) |
| `@spherefun/uplus.m` | `uplus` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L723) (inherited)<br>`+` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L724) (inherited) |
| `@spherefun/vals2coeffs.m` | `spherefun_vals2coeffs` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L335)<br>`vals2coeffs` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L351) |
| `@spherefun/vertcat.m` | `vcat` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L834)<br>`vertcat` in [src/spherefun/spherefun.jl](src/spherefun/spherefun.jl#L818) |
| `@spherefun/vscale.m` | `vscale` in [src/chebfun2/separableApprox.jl](src/chebfun2/separableApprox.jl#L514) (inherited) |

### @spherefunv

| MATLAB source | Julia counterpart |
| --- | --- |
| `@spherefunv/coeffs2.m` | `coeffs2` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L70) |
| `@spherefunv/coeffs2spherefunv.m` | `spherefunv_coeffs2spherefunv` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L90) |
| `@spherefunv/coeffs2vals.m` | `coeffs2vals` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L110)<br>`spherefunv_coeffs2vals` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L104) |
| `@spherefunv/compose.m` | `compose` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L159) |
| `@spherefunv/conj.m` | `conj` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L224) |
| `@spherefunv/cross.m` | `cross` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L695) |
| `@spherefunv/ctranspose.m` | `adjoint` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L272)<br>`ctranspose` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L268) |
| `@spherefunv/curl.m` | `curl` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L730) |
| `@spherefunv/diff.m` | `diff` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L748) |
| `@spherefunv/disp.m` | `disp` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L1135)<br>`show` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L1120) |
| `@spherefunv/display.m` | `show` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L1120) |
| `@spherefunv/div.m` | `div` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L780) |
| `@spherefunv/divergence.m` | `divergence` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L767) |
| `@spherefunv/dot.m` | `dot` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L713) |
| `@spherefunv/feval.m` | `feval` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L919) |
| `@spherefunv/get.m` | `get` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L938) |
| `@spherefunv/helmholtzdecomp.m` | `helmholtzdecomp` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L859) |
| `@spherefunv/horzcat.m` | `_spherefunv_horzcat` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L1055)<br>`hcat` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L1067)<br>`horzcat` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L1066) |
| `@spherefunv/imag.m` | `imag` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L245) |
| `@spherefunv/isempty.m` | `_spherefunv_isempty` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L21)<br>`isempty` in [src/spherefun/spherefunv.jl](src/spherefun/spherefunv.jl#L90) |
| `@spherefunv/ldivide.m` | `_spherefunv_ldivide` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L547)<br>`ldivide` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L581) |
| `@spherefunv/minandmax2est.m` | `minandmax2est` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L897) |
| `@spherefunv/minus.m` | `-` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L354)<br>`minus` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L344) |
| `@spherefunv/mldivide.m` | `\` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L639)<br>`_spherefunv_mldivide` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L585)<br>`mldivide` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L604) |
| `@spherefunv/mrdivide.m` | `/` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L637)<br>`_spherefunv_mrdivide` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L608)<br>`mrdivide` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L633) |
| `@spherefunv/mtimes.m` | `*` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L502)<br>`_spherefunv_mtimes` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L408)<br>`mtimes` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L486) |
| `@spherefunv/norm.m` | `norm` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L840) |
| `@spherefunv/normal.m` | `normal` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L809) |
| `@spherefunv/plus.m` | `+` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L351)<br>`plus` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L297) |
| `@spherefunv/power.m` | `_spherefunv_power` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L643)<br>`power` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L683) |
| `@spherefunv/rdivide.m` | `_spherefunv_rdivide` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L506)<br>`rdivide` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L542) |
| `@spherefunv/real.m` | `real` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L234) |
| `@spherefunv/size.m` | `_spherefunv_size` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L989)<br>`size` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L972) |
| `@spherefunv/spherefunv.m` | `SphereFunv` in [src/spherefun/types.jl](src/spherefun/types.jl#L80)<br>`spherefunv` in [src/spherefun/spherefunv.jl](src/spherefun/spherefunv.jl#L15) |
| `@spherefunv/subsref.m` | `getindex` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L1035)<br>`subsref` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L1042) |
| `@spherefunv/tangent.m` | `tangent` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L829) |
| `@spherefunv/times.m` | `*` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L502)<br>`times` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L367) |
| `@spherefunv/transpose.m` | `transpose` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L257) |
| `@spherefunv/uminus.m` | `-` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L354)<br>`_spherefunv_uminus` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L25)<br>`uminus` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L279) |
| `@spherefunv/unormal.m` | `spherefunv_unormal` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L135) |
| `@spherefunv/uplus.m` | `+` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L351)<br>`uplus` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L285) |
| `@spherefunv/vals2coeffs.m` | `spherefunv_vals2coeffs` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L119)<br>`vals2coeffs` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L125) |
| `@spherefunv/vertcat.m` | `_spherefunv_vertcat` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L1069)<br>`vcat` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L1111)<br>`vertcat` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L1109) |
| `@spherefunv/vort.m` | `vort` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L801) |
| `@spherefunv/vorticity.m` | `vorticity` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L788) |
| `@spherefunv/vscale.m` | `vscale` in [src/spherefun/spherefunv_methods.jl](src/spherefun/spherefunv_methods.jl#L56) |

### @stringParser

| MATLAB source | Julia counterpart |
| --- | --- |
| `@stringParser/lexer.m` | `_stringParser_lexer` in [src/chebop/ad/stringparser.jl](src/chebop/ad/stringparser.jl#L139) |
| `@stringParser/parSimp.m` | `stringParser_parSimp` in [src/chebop/ad/stringparser.jl](src/chebop/ad/stringparser.jl#L1192) |
| `@stringParser/parser.m` | `_stringParser_parser` in [src/chebop/ad/stringparser.jl](src/chebop/ad/stringparser.jl#L462) |
| `@stringParser/pref2inf.m` | `_stringParser_pref2inf` in [src/chebop/ad/stringparser.jl](src/chebop/ad/stringparser.jl#L1026) |
| `@stringParser/splitTree.m` | `_stringParser_splitTree` in [src/chebop/ad/stringparser.jl](src/chebop/ad/stringparser.jl#L874) |
| `@stringParser/splitTreeEIG.m` | `_stringParser_splitTreeEIG` in [src/chebop/ad/stringparser.jl](src/chebop/ad/stringparser.jl#L954) |
| `@stringParser/splitTreePDE.m` | `_stringParser_splitTreePDE` in [src/chebop/ad/stringparser.jl](src/chebop/ad/stringparser.jl#L893) |
| `@stringParser/str2anon.m` | `stringParser_str2anon` in [src/chebop/ad/stringparser.jl](src/chebop/ad/stringparser.jl#L1359) |
| `@stringParser/stringParser.m` | `stringParser` in [src/chebop/ad/stringparser.jl](src/chebop/ad/stringparser.jl#L22) |
| `@stringParser/tree2prefix.m` | `_stringParser_tree2prefix` in [src/chebop/ad/stringparser.jl](src/chebop/ad/stringparser.jl#L837) |

### @treeVar

| MATLAB source | Julia counterpart |
| --- | --- |
| `@treeVar/bivariate.m` | `_treeVar_bivariate` in [src/chebop/ad/treevar.jl](src/chebop/ad/treevar.jl#L80) |
| `@treeVar/expandTree.m` | `_treeVar_expandTree` in [src/chebop/ad/treevar_static.jl](src/chebop/ad/treevar_static.jl#L63) |
| `@treeVar/printTree.m` | `treeVar_printTree` in [src/chebop/ad/treevar_static.jl](src/chebop/ad/treevar_static.jl#L800) |
| `@treeVar/sortConditions.m` | `treeVar_sortConditions` in [src/chebop/ad/treevar_static.jl](src/chebop/ad/treevar_static.jl#L696) |
| `@treeVar/splitTree.m` | `_treeVar_splitTree` in [src/chebop/ad/treevar_static.jl](src/chebop/ad/treevar_static.jl#L219) |
| `@treeVar/toAnon.m` | `_treeVar_toAnon` in [src/chebop/ad/treevar_static.jl](src/chebop/ad/treevar_static.jl#L481) |
| `@treeVar/toFirstOrder.m` | `treeVar_toFirstOrder` in [src/chebop/ad/treevar_static.jl](src/chebop/ad/treevar_static.jl#L561) |
| `@treeVar/toRHS.m` | `_treeVar_toRHS` in [src/chebop/ad/treevar_static.jl](src/chebop/ad/treevar_static.jl#L502) |
| `@treeVar/tree2infix.m` | `_treeVar_tree2infix` in [src/chebop/ad/treevar_static.jl](src/chebop/ad/treevar_static.jl#L369) |
| `@treeVar/treeVar.m` | `TreeVar` in [src/chebop/types_ad.jl](src/chebop/types_ad.jl#L44)<br>`treeVar` in [src/chebop/ad/treevar.jl](src/chebop/ad/treevar.jl#L33) |
| `@treeVar/univariate.m` | `_treeVar_univariate` in [src/chebop/ad/treevar.jl](src/chebop/ad/treevar.jl#L67) |

### @trigcolloc

| MATLAB source | Julia counterpart |
| --- | --- |
| `@trigcolloc/cumsum.m` | `cumsum` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L691) |
| `@trigcolloc/cumsummat.m` | `cumsummat` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L575) |
| `@trigcolloc/diff.m` | `diff` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L703) |
| `@trigcolloc/diffmat.m` | `trigcolloc_diffmat` in [src/toplevel/colloc.jl](src/toplevel/colloc.jl#L161) |
| `@trigcolloc/equationPoints.m` | `equationPoints` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L714) |
| `@trigcolloc/fred.m` | `fred` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L446) |
| `@trigcolloc/functionPoints.m` | `functionPoints` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L716) |
| `@trigcolloc/getExpmDimAdjust.m` | `getExpmDimAdjust` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L720) |
| `@trigcolloc/reduce.m` | `reduce` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L723) |
| `@trigcolloc/sum.m` | `sum` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L531) |
| `@trigcolloc/toFunctionIn.m` | `toFunctionIn` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L730) |
| `@trigcolloc/toFunctionOut.m` | `toFunctionOut` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L738) |
| `@trigcolloc/toValues.m` | `toValues` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L779) |
| `@trigcolloc/trigcolloc.m` | `TrigColloc` in [src/linop/types.jl](src/linop/types.jl#L190)<br>`TrigColloc` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L65)<br>`trigcolloc` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L48) |
| `@trigcolloc/volt.m` | `volt` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L788) |

### @trigspec

| MATLAB source | Julia counterpart |
| --- | --- |
| `@trigspec/convertOperator.m` | `_trigspec_convertOperator` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L689)<br>`convertOperator` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L710) |
| `@trigspec/diff.m` | `diff` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L713) |
| `@trigspec/diffmat.m` | `trigspec_diffmat` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L729) |
| `@trigspec/getExpmDimAdjust.m` | `getExpmDimAdjust` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L753) |
| `@trigspec/mult.m` | `mult` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L756) |
| `@trigspec/multmat.m` | `trigspec_multmat` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L771) |
| `@trigspec/quasi2diffmat.m` | `quasi2diffmat` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L794) |
| `@trigspec/reduce.m` | `reduce` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L809) |
| `@trigspec/rhs.m` | `rhs` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L816) |
| `@trigspec/toFunctionIn.m` | `toFunctionIn` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L823) |
| `@trigspec/toFunctionOut.m` | `toFunctionOut` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L835) |
| `@trigspec/toValues.m` | `toValues` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L862) |
| `@trigspec/trigspec.m` | `TrigSpec` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L54)<br>`TrigSpec` in [src/linop/types.jl](src/linop/types.jl#L221)<br>`trigspec` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L43) |

### @trigtech

| MATLAB source | Julia counterpart |
| --- | --- |
| `@trigtech/abs.m` | `abs` in [src/trigtech/arith.jl](src/trigtech/arith.jl#L360) |
| `@trigtech/alias.m` | `alias` in [src/trigtech/core.jl](src/trigtech/core.jl#L677) |
| `@trigtech/and.m` | `&` in [src/trigtech/arith.jl](src/trigtech/arith.jl#L437)<br>`and` in [src/trigtech/arith.jl](src/trigtech/arith.jl#L430) |
| `@trigtech/any.m` | `any` in [src/trigtech/arith.jl](src/trigtech/arith.jl#L455) |
| `@trigtech/assignColumns.m` | `assignColumns` in [src/trigtech/misc.jl](src/trigtech/misc.jl#L218) |
| `@trigtech/cell2mat.m` | `cell2mat` in [src/trigtech/misc.jl](src/trigtech/misc.jl#L297) |
| `@trigtech/chebcoeffs.m` | `chebcoeffs` in [src/trigtech/misc.jl](src/trigtech/misc.jl#L135) |
| `@trigtech/circconv.m` | `circconv` in [src/trigtech/calculus.jl](src/trigtech/calculus.jl#L362) |
| `@trigtech/circshift.m` | `circshift` in [src/trigtech/calculus.jl](src/trigtech/calculus.jl#L333) |
| `@trigtech/classicCheck.m` | `classicCheck` in [src/trigtech/core.jl](src/trigtech/core.jl#L477) |
| `@trigtech/coeffs2vals.m` | `coeffs2vals` in [src/trigtech/core.jl](src/trigtech/core.jl#L651) |
| `@trigtech/compose.m` | `compose` in [src/trigtech/calculus.jl](src/trigtech/calculus.jl#L250) |
| `@trigtech/conj.m` | `conj` in [src/trigtech/arith.jl](src/trigtech/arith.jl#L415) |
| `@trigtech/conv.m` | `conv` in [src/trigtech/misc.jl](src/trigtech/misc.jl#L385) |
| `@trigtech/ctranspose.m` | `adjoint` in [src/trigtech/misc.jl](src/trigtech/misc.jl#L399) |
| `@trigtech/cumsum.m` | `cumsum` in [src/trigtech/calculus.jl](src/trigtech/calculus.jl#L36) |
| `@trigtech/diff.m` | `diff` in [src/trigtech/calculus.jl](src/trigtech/calculus.jl#L111) |
| `@trigtech/diffmat.m` | `diffmat` in [src/trigtech/core.jl](src/trigtech/core.jl#L755) |
| `@trigtech/dispData.m` | `dispData` in [src/trigtech/misc.jl](src/trigtech/misc.jl#L405) |
| `@trigtech/domainCheck.m` | `domainCheck` in [src/trigtech/misc.jl](src/trigtech/misc.jl#L368) |
| `@trigtech/extractColumns.m` | `extractColumns` in [src/trigtech/misc.jl](src/trigtech/misc.jl#L203) |
| `@trigtech/feval.m` | `feval` in [src/trigtech/feval.jl](src/trigtech/feval.jl#L113) |
| `@trigtech/fliplr.m` | `fliplr` in [src/trigtech/misc.jl](src/trigtech/misc.jl#L338) |
| `@trigtech/flipud.m` | `flipud` in [src/trigtech/misc.jl](src/trigtech/misc.jl#L346) |
| `@trigtech/fracInt.m` | `fracInt` in [src/trigtech/misc.jl](src/trigtech/misc.jl#L391) |
| `@trigtech/get.m` | `get` in [src/trigtech/feval.jl](src/trigtech/feval.jl#L176) |
| `@trigtech/happinessCheck.m` | `happinessCheck` in [src/trigtech/core.jl](src/trigtech/core.jl#L373) |
| `@trigtech/horner.m` | `horner` in [src/trigtech/feval.jl](src/trigtech/feval.jl#L19) |
| `@trigtech/horzcat.m` | `hcat` in [src/trigtech/misc.jl](src/trigtech/misc.jl#L319) |
| `@trigtech/imag.m` | `imag` in [src/trigtech/arith.jl](src/trigtech/arith.jl#L401) |
| `@trigtech/innerProduct.m` | `innerProduct` in [src/trigtech/calculus.jl](src/trigtech/calculus.jl#L400) |
| `@trigtech/isempty.m` | `isempty` in [src/trigtech/feval.jl](src/trigtech/feval.jl#L138) |
| `@trigtech/isequal.m` | `isequal` in [src/trigtech/feval.jl](src/trigtech/feval.jl#L196) |
| `@trigtech/isfinite.m` | `isfinite` in [src/trigtech/feval.jl](src/trigtech/feval.jl#L203) |
| `@trigtech/isinf.m` | `isinf` in [src/trigtech/feval.jl](src/trigtech/feval.jl#L205) |
| `@trigtech/isnan.m` | `isnan` in [src/trigtech/feval.jl](src/trigtech/feval.jl#L207) |
| `@trigtech/isreal.m` | `isreal` in [src/trigtech/feval.jl](src/trigtech/feval.jl#L145) |
| `@trigtech/iszero.m` | `iszero` in [src/trigtech/feval.jl](src/trigtech/feval.jl#L215) |
| `@trigtech/jaccoeffs.m` | `jaccoeffs` in [src/trigtech/misc.jl](src/trigtech/misc.jl#L181) |
| `@trigtech/ldivide.m` | `ldivide` in [src/trigtech/arith.jl](src/trigtech/arith.jl#L270) |
| `@trigtech/legcoeffs.m` | `legcoeffs` in [src/trigtech/misc.jl](src/trigtech/misc.jl#L178) |
| `@trigtech/length.m` | `length` in [src/trigtech/feval.jl](src/trigtech/feval.jl#L140) |
| `@trigtech/make.m` | `make` in [src/trigtech/core.jl](src/trigtech/core.jl#L234) |
| `@trigtech/mat2cell.m` | `mat2cell` in [src/trigtech/misc.jl](src/trigtech/misc.jl#L259) |
| `@trigtech/max.m` | `findmax` in [src/trigtech/misc.jl](src/trigtech/misc.jl#L115)<br>`maximum` in [src/trigtech/misc.jl](src/trigtech/misc.jl#L113) |
| `@trigtech/min.m` | `findmin` in [src/trigtech/misc.jl](src/trigtech/misc.jl#L122)<br>`minimum` in [src/trigtech/misc.jl](src/trigtech/misc.jl#L120) |
| `@trigtech/minandmax.m` | `minandmax` in [src/trigtech/misc.jl](src/trigtech/misc.jl#L110) |
| `@trigtech/minus.m` | `-` in [src/trigtech/arith.jl](src/trigtech/arith.jl#L85)<br>`minus` in [src/trigtech/arith.jl](src/trigtech/arith.jl#L88) |
| `@trigtech/mldivide.m` | `\` in [src/trigtech/arith.jl](src/trigtech/arith.jl#L333)<br>`mldivide` in [src/trigtech/arith.jl](src/trigtech/arith.jl#L323) |
| `@trigtech/mrdivide.m` | `/` in [src/trigtech/arith.jl](src/trigtech/arith.jl#L313)<br>`mrdivide` in [src/trigtech/arith.jl](src/trigtech/arith.jl#L281) |
| `@trigtech/mtimes.m` | `*` in [src/trigtech/arith.jl](src/trigtech/arith.jl#L214)<br>`mtimes` in [src/trigtech/arith.jl](src/trigtech/arith.jl#L177) |
| `@trigtech/normest.m` | `normest` in [src/trigtech/feval.jl](src/trigtech/feval.jl#L160) |
| `@trigtech/or.m` | `or` in [src/trigtech/arith.jl](src/trigtech/arith.jl#L440)<br>`|` in [src/trigtech/arith.jl](src/trigtech/arith.jl#L447) |
| `@trigtech/parseDataInputs.m` | `trigtech_parseDataInputs` in [src/trigtech/core.jl](src/trigtech/core.jl#L172) |
| `@trigtech/plateauCheck.m` | `plateauCheck` in [src/trigtech/core.jl](src/trigtech/core.jl#L582) |
| `@trigtech/plus.m` | `+` in [src/trigtech/arith.jl](src/trigtech/arith.jl#L71)<br>`plus` in [src/trigtech/arith.jl](src/trigtech/arith.jl#L27) |
| `@trigtech/points.m` | `points` in [src/trigtech/feval.jl](src/trigtech/feval.jl#L163) |
| `@trigtech/poly.m` | `poly` in [src/trigtech/misc.jl](src/trigtech/misc.jl#L185) |
| `@trigtech/populate.m` | `populate` in [src/trigtech/core.jl](src/trigtech/core.jl#L256) |
| `@trigtech/power.m` | `power` in [src/trigtech/arith.jl](src/trigtech/arith.jl#L344) |
| `@trigtech/prolong.m` | `prolong` in [src/trigtech/calculus.jl](src/trigtech/calculus.jl#L203) |
| `@trigtech/qr.m` | `qr` in [src/trigtech/calculus.jl](src/trigtech/calculus.jl#L443) |
| `@trigtech/quadwts.m` | `quadwts` in [src/trigtech/core.jl](src/trigtech/core.jl#L621) |
| `@trigtech/rdivide.m` | `rdivide` in [src/trigtech/arith.jl](src/trigtech/arith.jl#L225) |
| `@trigtech/real.m` | `real` in [src/trigtech/arith.jl](src/trigtech/arith.jl#L386) |
| `@trigtech/refine.m` | `refine` in [src/trigtech/core.jl](src/trigtech/core.jl#L318) |
| `@trigtech/restrict.m` | `restrict` in [src/trigtech/calculus.jl](src/trigtech/calculus.jl#L298) |
| `@trigtech/roots.m` | `roots` in [src/trigtech/misc.jl](src/trigtech/misc.jl#L49) |
| `@trigtech/sample.m` | `sample` in [src/trigtech/feval.jl](src/trigtech/feval.jl#L230) |
| `@trigtech/sampleTest.m` | `sampleTest` in [src/trigtech/core.jl](src/trigtech/core.jl#L590) |
| `@trigtech/sign.m` | `sign` in [src/trigtech/arith.jl](src/trigtech/arith.jl#L372) |
| `@trigtech/simplify.m` | `simplify` in [src/trigtech/calculus.jl](src/trigtech/calculus.jl#L159) |
| `@trigtech/size.m` | `size` in [src/trigtech/feval.jl](src/trigtech/feval.jl#L141) |
| `@trigtech/standardCheck.m` | `standardCheck` in [src/trigtech/core.jl](src/trigtech/core.jl#L425) |
| `@trigtech/sum.m` | `sum` in [src/trigtech/calculus.jl](src/trigtech/calculus.jl#L13) |
| `@trigtech/techPref.m` | `techPref` in [src/trigtech/core.jl](src/trigtech/core.jl#L147) |
| `@trigtech/tensorGrid.m` | `tensorGrid` in [src/trigtech/core.jl](src/trigtech/core.jl#L805) |
| `@trigtech/times.m` | `*` in [src/trigtech/arith.jl](src/trigtech/arith.jl#L214)<br>`times` in [src/trigtech/arith.jl](src/trigtech/arith.jl#L103) |
| `@trigtech/transpose.m` | `transpose` in [src/trigtech/misc.jl](src/trigtech/misc.jl#L396) |
| `@trigtech/trigcoeffs.m` | `trigcoeffs` in [src/trigtech/misc.jl](src/trigtech/misc.jl#L151) |
| `@trigtech/trigpts.m` | `trigpts` in [src/trigtech/core.jl](src/trigtech/core.jl#L608) |
| `@trigtech/trigtech.m` | `trigtech` in [src/trigtech/core.jl](src/trigtech/core.jl#L198) |
| `@trigtech/truncCoeffs.m` | `truncCoeffs` in [src/trigtech/misc.jl](src/trigtech/misc.jl#L192) |
| `@trigtech/uminus.m` | `-` in [src/trigtech/arith.jl](src/trigtech/arith.jl#L85)<br>`uminus` in [src/trigtech/arith.jl](src/trigtech/arith.jl#L79) |
| `@trigtech/uplus.m` | `+` in [src/trigtech/arith.jl](src/trigtech/arith.jl#L71)<br>`uplus` in [src/trigtech/arith.jl](src/trigtech/arith.jl#L75) |
| `@trigtech/vals2coeffs.m` | `vals2coeffs` in [src/trigtech/core.jl](src/trigtech/core.jl#L630) |
| `@trigtech/vscale.m` | `vscale` in [src/trigtech/feval.jl](src/trigtech/feval.jl#L148) |

### @ultraS

| MATLAB source | Julia counterpart |
| --- | --- |
| `@ultraS/convert.m` | `_ultraS_convert` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L329) |
| `@ultraS/convertmat.m` | `ultraS_convertmat` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L347) |
| `@ultraS/diff.m` | `diff` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L390) |
| `@ultraS/diffmat.m` | `ultraS_diffmat` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L411) |
| `@ultraS/getExpmDimAdjust.m` | `getExpmDimAdjust` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L430) |
| `@ultraS/mult.m` | `mult` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L441) |
| `@ultraS/multmat.m` | `ultraS_multmat` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L465) |
| `@ultraS/quasi2diffmat.m` | `quasi2diffmat` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L535) |
| `@ultraS/reduce.m` | `reduce` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L558) |
| `@ultraS/rhs.m` | `rhs` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L614) |
| `@ultraS/spconvert.m` | `ultraS_spconvert` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L361) |
| `@ultraS/sphankel.m` | `ultraS_sphankel` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L522) |
| `@ultraS/toFunctionIn.m` | `toFunctionIn` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L634) |
| `@ultraS/toFunctionOut.m` | `toFunctionOut` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L648) |
| `@ultraS/toValues.m` | `toValues` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L667) |
| `@ultraS/ultraS.m` | `UltraS` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L50)<br>`UltraS` in [src/linop/types.jl](src/linop/types.jl#L205)<br>`ultraS` in [src/linop/coeffsdiscretization.jl](src/linop/coeffsdiscretization.jl#L35) |

### @unbndfun

| MATLAB source | Julia counterpart |
| --- | --- |
| `@unbndfun/changeMap.m` | `changeMap` in [src/classicfun/unbndfun.jl](src/classicfun/unbndfun.jl#L103) |
| `@unbndfun/compose.m` | `compose` in [src/classicfun/unbndfun.jl](src/classicfun/unbndfun.jl#L116) |
| `@unbndfun/createMap.m` | `createMap` in [src/classicfun/unbndfun.jl](src/classicfun/unbndfun.jl#L99) |
| `@unbndfun/cumsum.m` | `cumsum` in [src/classicfun/unbndfun.jl](src/classicfun/unbndfun.jl#L150) |
| `@unbndfun/diff.m` | `diff` in [src/classicfun/unbndfun.jl](src/classicfun/unbndfun.jl#L195) |
| `@unbndfun/feval.m` | `feval` in [src/classicfun/unbndfun.jl](src/classicfun/unbndfun.jl#L218) |
| `@unbndfun/flipud.m` | `flipud` in [src/classicfun/unbndfun.jl](src/classicfun/unbndfun.jl#L234) |
| `@unbndfun/fracInt.m` | `fracInt` in [src/classicfun/unbndfun.jl](src/classicfun/unbndfun.jl#L238) |
| `@unbndfun/innerProduct.m` | `innerProduct` in [src/classicfun/unbndfun.jl](src/classicfun/unbndfun.jl#L247) |
| `@unbndfun/make.m` | `make` in [src/classicfun/unbndfun.jl](src/classicfun/unbndfun.jl#L96) |
| `@unbndfun/mldivide.m` | `\` in [src/classicfun/unbndfun.jl](src/classicfun/unbndfun.jl#L267)<br>`mldivide` in [src/classicfun/unbndfun.jl](src/classicfun/unbndfun.jl#L266) |
| `@unbndfun/mrdivide.m` | `/` in [src/classicfun/unbndfun.jl](src/classicfun/unbndfun.jl#L302)<br>`mrdivide` in [src/classicfun/unbndfun.jl](src/classicfun/unbndfun.jl#L270) |
| `@unbndfun/poly.m` | `poly` in [src/classicfun/unbndfun.jl](src/classicfun/unbndfun.jl#L380) |
| `@unbndfun/qr.m` | `qr` in [src/classicfun/unbndfun.jl](src/classicfun/unbndfun.jl#L384) |
| `@unbndfun/restrict.m` | `restrict` in [src/classicfun/unbndfun.jl](src/classicfun/unbndfun.jl#L394) |
| `@unbndfun/roots.m` | `roots` in [src/classicfun/unbndfun.jl](src/classicfun/unbndfun.jl#L459) |
| `@unbndfun/sum.m` | `sum` in [src/classicfun/unbndfun.jl](src/classicfun/unbndfun.jl#L512) |
| `@unbndfun/unbndfun.m` | `unbndfun` in [src/classicfun/unbndfun.jl](src/classicfun/unbndfun.jl#L14) |

### @valsDiscretization

| MATLAB source | Julia counterpart |
| --- | --- |
| `@valsDiscretization/expm.m` | `expm` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L324) |
| `@valsDiscretization/eye.m` | `eye` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L109) |
| `@valsDiscretization/instantiate.m` | `instantiate` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L241) |
| `@valsDiscretization/isFactored.m` | `isFactored` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L278) |
| `@valsDiscretization/mldivide.m` | `mldivide` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L297) |
| `@valsDiscretization/mtimes.m` | **MISSING** (9 lines). The upstream method calls itself through `*` and raises `MATLAB:lang:StackOverflow` in R2025a. |
| `@valsDiscretization/mult.m` | `mult` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L118) |
| `@valsDiscretization/outer.m` | `outer` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L121) |
| `@valsDiscretization/plus.m` | **MISSING** (9 lines). The upstream method calls itself through `+` and raises `MATLAB:lang:StackOverflow` in R2025a. |
| `@valsDiscretization/points.m` | `valsDiscretization_points` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L137) |
| `@valsDiscretization/rhs.m` | `rhs` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L208) |
| `@valsDiscretization/scale.m` | `scale` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L231) |
| `@valsDiscretization/uminus.m` | **MISSING** (9 lines). The upstream method calls itself through unary `-` and raises `MATLAB:lang:StackOverflow` in R2025a. |
| `@valsDiscretization/uplus.m` | `uplus` and unary `+` in [src/linop/valsdiscretization_uplus.jl](src/linop/valsdiscretization_uplus.jl) |
| `@valsDiscretization/valsDiscretization.m` | `ValsDiscretization` in [src/linop/types.jl](src/linop/types.jl#L144) and `_valsDiscretization_init` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L5) |
| `@valsDiscretization/zero.m` | `zero` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L112) |
| `@valsDiscretization/zeros.m` | `zeros` in [src/linop/valsdiscretization.jl](src/linop/valsdiscretization.jl#L115) |

## Test inventory

### adchebfun

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/adchebfun/test_airy.m` | [test/adchebfun/test_airy.jl](test/adchebfun/test_airy.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/adchebfun/test_bessel.m` | [test/adchebfun/test_bessel.jl](test/adchebfun/test_bessel.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/adchebfun/test_cumprodProd.m` | [test/adchebfun/test_cumprodProd.jl](test/adchebfun/test_cumprodProd.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/adchebfun/test_cumsumDiffSumMean.m` | [test/adchebfun/test_cumsumDiffSumMean.jl](test/adchebfun/test_cumsumDiffSumMean.jl) | 3 / 1 | 4 / 0 / 0 | Count matched including the unindexed result |
| `tests/adchebfun/test_deflationFun.m` | [test/adchebfun/test_deflationFun.jl](test/adchebfun/test_deflationFun.jl) | 0 / 1 | 5 / 0 / 0 | The aggregate runs 12 callbacks. Each Julia iteration checks value, Taylor order, and linearity, matching the 36 results from `adchebfun.testUnary`. Four large-root checks are Julia regressions. |
| `tests/adchebfun/test_ellipj.m` | [test/adchebfun/test_ellipj.jl](test/adchebfun/test_ellipj.jl) | 3 / 1 | 3 / 0 / 0 | Count matched |
| `tests/adchebfun/test_erf.m` | [test/adchebfun/test_erf.jl](test/adchebfun/test_erf.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/adchebfun/test_expLog.m` | [test/adchebfun/test_expLog.jl](test/adchebfun/test_expLog.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/adchebfun/test_fevalJump.m` | [test/adchebfun/test_fevalJump.jl](test/adchebfun/test_fevalJump.jl) | 4 / 1 | 4 / 0 / 0 | Count matched |
| `tests/adchebfun/test_fred.m` | [test/adchebfun/test_fred.jl](test/adchebfun/test_fred.jl) | 3 / 1 | 3 / 0 / 0 | Count matched |
| `tests/adchebfun/test_innerProduct.m` | [test/adchebfun/test_innerProduct.jl](test/adchebfun/test_innerProduct.jl) | 3 / 1 | 4 / 0 / 0 | Count matched including the unindexed result |
| `tests/adchebfun/test_linearityDetection.m` | [test/adchebfun/test_linearityDetection.jl](test/adchebfun/test_linearityDetection.jl) | 12 / 1 | 12 / 0 / 0 | Count matched |
| `tests/adchebfun/test_lintest_rdivide.m` | [test/adchebfun/test_lintest_rdivide.jl](test/adchebfun/test_lintest_rdivide.jl) | 15 / 1 | 15 / 0 / 0 | Count matched |
| `tests/adchebfun/test_lintest_times.m` | [test/adchebfun/test_lintest_times.jl](test/adchebfun/test_lintest_times.jl) | 15 / 1 | 15 / 0 / 0 | Count matched |
| `tests/adchebfun/test_norm.m` | [test/adchebfun/test_norm.jl](test/adchebfun/test_norm.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/adchebfun/test_plusMinus.m` | [test/adchebfun/test_plusMinus.jl](test/adchebfun/test_plusMinus.jl) | 3 / 1 | 3 / 0 / 0 | Count matched |
| `tests/adchebfun/test_pow2Sqrt.m` | [test/adchebfun/test_pow2Sqrt.jl](test/adchebfun/test_pow2Sqrt.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/adchebfun/test_power.m` | [test/adchebfun/test_power.jl](test/adchebfun/test_power.jl) | 3 / 1 | 3 / 0 / 0 | Count matched |
| `tests/adchebfun/test_rdivide.m` | [test/adchebfun/test_rdivide.jl](test/adchebfun/test_rdivide.jl) | 7 / 1 | 7 / 0 / 0 | Count matched |
| `tests/adchebfun/test_seed.m` | [test/adchebfun/test_seed.jl](test/adchebfun/test_seed.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/adchebfun/test_times.m` | [test/adchebfun/test_times.jl](test/adchebfun/test_times.jl) | 3 / 1 | 4 / 0 / 0 | Count matched including the unindexed result |
| `tests/adchebfun/test_trig1.m` | [test/adchebfun/test_trig1.jl](test/adchebfun/test_trig1.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/adchebfun/test_trig2.m` | [test/adchebfun/test_trig2.jl](test/adchebfun/test_trig2.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/adchebfun/test_trig3.m` | [test/adchebfun/test_trig3.jl](test/adchebfun/test_trig3.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/adchebfun/test_trig4.m` | [test/adchebfun/test_trig4.jl](test/adchebfun/test_trig4.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/adchebfun/test_volt.m` | [test/adchebfun/test_volt.jl](test/adchebfun/test_volt.jl) | 3 / 1 | 3 / 0 / 0 | Count matched |

### ballfun

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/ballfun/test_abs.m` | [test/ballfun/test_abs.jl](test/ballfun/test_abs.jl) | 4 / 1 | 4 / 0 / 0 | Count matched |
| `tests/ballfun/test_ballfun.m` | [test/ballfun/test_ballfun.jl](test/ballfun/test_ballfun.jl) | 15 / 1 | 15 / 0 / 0 | Count matched |
| `tests/ballfun/test_coeffs2vals.m` | [test/ballfun/test_coeffs2vals.jl](test/ballfun/test_coeffs2vals.jl) | 2 / 1 | 2 / 0 / 0 | Count matched |
| `tests/ballfun/test_coeffs3.m` | [test/ballfun/test_coeffs3.jl](test/ballfun/test_coeffs3.jl) | 5 / 1 | 5 / 0 / 0 | Count matched |
| `tests/ballfun/test_conj.m` | [test/ballfun/test_conj.jl](test/ballfun/test_conj.jl) | 1 / 1 | 1 / 0 / 0 | Count matched |
| `tests/ballfun/test_constructor.m` | [test/ballfun/test_constructor.jl](test/ballfun/test_constructor.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/ballfun/test_cos.m` | [test/ballfun/test_cos.jl](test/ballfun/test_cos.jl) | 1 / 1 | 1 / 0 / 0 | Count matched |
| `tests/ballfun/test_cosh.m` | [test/ballfun/test_cosh.jl](test/ballfun/test_cosh.jl) | 1 / 1 | 1 / 0 / 0 | Count matched |
| `tests/ballfun/test_diff.m` | [test/ballfun/test_diff.jl](test/ballfun/test_diff.jl) | 8 / 1 | 8 / 0 / 0 | Count matched |
| `tests/ballfun/test_diskfun.m` | [test/ballfun/test_diskfun.jl](test/ballfun/test_diskfun.jl) | 6 / 1 | 6 / 0 / 0 | Count matched |
| `tests/ballfun/test_exp.m` | [test/ballfun/test_exp.jl](test/ballfun/test_exp.jl) | 1 / 1 | 1 / 0 / 0 | Count matched |
| `tests/ballfun/test_feval.m` | [test/ballfun/test_feval.jl](test/ballfun/test_feval.jl) | 10 / 1 | 10 / 0 / 0 | Count matched |
| `tests/ballfun/test_gradient.m` | [test/ballfun/test_gradient.jl](test/ballfun/test_gradient.jl) | 1 / 1 | 1 / 0 / 0 | Count matched |
| `tests/ballfun/test_helmholtz.m` | [test/ballfun/test_helmholtz.jl](test/ballfun/test_helmholtz.jl) | 38 / 1 | 38 / 0 / 0 | Count matched |
| `tests/ballfun/test_imag.m` | [test/ballfun/test_imag.jl](test/ballfun/test_imag.jl) | 2 / 1 | 2 / 0 / 0 | Count matched |
| `tests/ballfun/test_isempty.m` | [test/ballfun/test_isempty.jl](test/ballfun/test_isempty.jl) | 2 / 1 | 2 / 0 / 0 | Count matched |
| `tests/ballfun/test_isequal.m` | [test/ballfun/test_isequal.jl](test/ballfun/test_isequal.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/ballfun/test_iszero.m` | [test/ballfun/test_iszero.jl](test/ballfun/test_iszero.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/ballfun/test_laplacian.m` | [test/ballfun/test_laplacian.jl](test/ballfun/test_laplacian.jl) | 1 / 1 | 1 / 0 / 0 | Count matched |
| `tests/ballfun/test_log.m` | [test/ballfun/test_log.jl](test/ballfun/test_log.jl) | 3 / 1 | 3 / 0 / 0 | Count matched |
| `tests/ballfun/test_mean.m` | [test/ballfun/test_mean.jl](test/ballfun/test_mean.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/ballfun/test_mean2.m` | [test/ballfun/test_mean2.jl](test/ballfun/test_mean2.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/ballfun/test_mean3.m` | [test/ballfun/test_mean3.jl](test/ballfun/test_mean3.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/ballfun/test_minus.m` | [test/ballfun/test_minus.jl](test/ballfun/test_minus.jl) | 2 / 1 | 2 / 0 / 0 | Count matched |
| `tests/ballfun/test_mrdivide.m` | [test/ballfun/test_mrdivide.jl](test/ballfun/test_mrdivide.jl) | 3 / 1 | 3 / 0 / 0 | Count matched |
| `tests/ballfun/test_mtimes.m` | [test/ballfun/test_mtimes.jl](test/ballfun/test_mtimes.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/ballfun/test_norm.m` | [test/ballfun/test_norm.jl](test/ballfun/test_norm.jl) | 1 / 1 | 1 / 0 / 0 | Count matched |
| `tests/ballfun/test_plus.m` | [test/ballfun/test_plus.jl](test/ballfun/test_plus.jl) | 6 / 1 | 6 / 0 / 0 | Count matched |
| `tests/ballfun/test_poisson.m` | [test/ballfun/test_poisson.jl](test/ballfun/test_poisson.jl) | 2 / 1 | 2 / 0 / 0 | Count matched |
| `tests/ballfun/test_power.m` | [test/ballfun/test_power.jl](test/ballfun/test_power.jl) | 1 / 0 | 2 / 0 / 1 | The MATLAB power comparison is present. Two Julia checks cover a function exponent and an unsupported mixed type. |
| `tests/ballfun/test_real.m` | [test/ballfun/test_real.jl](test/ballfun/test_real.jl) | 2 / 1 | 2 / 0 / 0 | Count matched |
| `tests/ballfun/test_rotate.m` | [test/ballfun/test_rotate.jl](test/ballfun/test_rotate.jl) | 4 / 1 | 4 / 0 / 0 | Count matched |
| `tests/ballfun/test_sample.m` | [test/ballfun/test_sample.jl](test/ballfun/test_sample.jl) | 3 / 1 | 3 / 0 / 0 | Count matched |
| `tests/ballfun/test_sin.m` | [test/ballfun/test_sin.jl](test/ballfun/test_sin.jl) | 1 / 1 | 1 / 0 / 0 | Count matched |
| `tests/ballfun/test_sinh.m` | [test/ballfun/test_sinh.jl](test/ballfun/test_sinh.jl) | 1 / 1 | 1 / 0 / 0 | Count matched |
| `tests/ballfun/test_size.m` | [test/ballfun/test_size.jl](test/ballfun/test_size.jl) | 2 / 1 | 2 / 0 / 0 | Count matched |
| `tests/ballfun/test_solharm.m` | [test/ballfun/test_solharm.jl](test/ballfun/test_solharm.jl) | 14 / 1 | 14 / 0 / 0 | Count matched |
| `tests/ballfun/test_spherefun.m` | [test/ballfun/test_spherefun.jl](test/ballfun/test_spherefun.jl) | 3 / 1 | 3 / 0 / 0 | Count matched |
| `tests/ballfun/test_sqrt.m` | [test/ballfun/test_sqrt.jl](test/ballfun/test_sqrt.jl) | 2 / 1 | 2 / 0 / 0 | Count matched |
| `tests/ballfun/test_sum.m` | [test/ballfun/test_sum.jl](test/ballfun/test_sum.jl) | 4 / 1 | 4 / 0 / 0 | Count matched |
| `tests/ballfun/test_sum2.m` | [test/ballfun/test_sum2.jl](test/ballfun/test_sum2.jl) | 3 / 1 | 3 / 0 / 0 | Count matched |
| `tests/ballfun/test_sum3.m` | [test/ballfun/test_sum3.jl](test/ballfun/test_sum3.jl) | 3 / 1 | 3 / 0 / 0 | Count matched |
| `tests/ballfun/test_tan.m` | [test/ballfun/test_tan.jl](test/ballfun/test_tan.jl) | 1 / 1 | 1 / 0 / 0 | Count matched |
| `tests/ballfun/test_tanh.m` | [test/ballfun/test_tanh.jl](test/ballfun/test_tanh.jl) | 1 / 1 | 1 / 0 / 0 | Count matched |
| `tests/ballfun/test_times.m` | [test/ballfun/test_times.jl](test/ballfun/test_times.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/ballfun/test_uminus.m` | [test/ballfun/test_uminus.jl](test/ballfun/test_uminus.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/ballfun/test_uplus.m` | [test/ballfun/test_uplus.jl](test/ballfun/test_uplus.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/ballfun/test_vals2coeffs.m` | [test/ballfun/test_vals2coeffs.jl](test/ballfun/test_vals2coeffs.jl) | 3 / 1 | 3 / 0 / 0 | Count matched |
| `tests/ballfun/test_vscale.m` | [test/ballfun/test_vscale.jl](test/ballfun/test_vscale.jl) | 3 / 1 | 3 / 0 / 0 | Count matched |

### ballfunv

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/ballfunv/test_HelmholtzDecomposition.m` | [test/ballfunv/test_HelmholtzDecomposition.jl](test/ballfunv/test_HelmholtzDecomposition.jl) | 4 / 1 | 4 / 0 / 0 | Count matched |
| `tests/ballfunv/test_PTdecomposition.m` | [test/ballfunv/test_PTdecomposition.jl](test/ballfunv/test_PTdecomposition.jl) | 8 / 1 | 8 / 0 / 0 | Count matched |
| `tests/ballfunv/test_conj.m` | [test/ballfunv/test_conj.jl](test/ballfunv/test_conj.jl) | 3 / 1 | 3 / 0 / 0 | Count matched |
| `tests/ballfunv/test_constructor.m` | [test/ballfunv/test_constructor.jl](test/ballfunv/test_constructor.jl) | 3 / 1 | 3 / 0 / 0 | Count matched |
| `tests/ballfunv/test_cross.m` | [test/ballfunv/test_cross.jl](test/ballfunv/test_cross.jl) | 3 / 1 | 3 / 0 / 0 | Count matched |
| `tests/ballfunv/test_curl.m` | [test/ballfunv/test_curl.jl](test/ballfunv/test_curl.jl) | 1 / 1 | 1 / 0 / 0 | Count matched |
| `tests/ballfunv/test_divergence.m` | [test/ballfunv/test_divergence.jl](test/ballfunv/test_divergence.jl) | 2 / 1 | 2 / 0 / 0 | Count matched |
| `tests/ballfunv/test_dot.m` | [test/ballfunv/test_dot.jl](test/ballfunv/test_dot.jl) | 3 / 1 | 3 / 0 / 0 | Count matched |
| `tests/ballfunv/test_feval.m` | [test/ballfunv/test_feval.jl](test/ballfunv/test_feval.jl) | 2 / 1 | 2 / 0 / 0 | Count matched |
| `tests/ballfunv/test_imag.m` | [test/ballfunv/test_imag.jl](test/ballfunv/test_imag.jl) | 3 / 1 | 3 / 0 / 0 | Count matched |
| `tests/ballfunv/test_isempty.m` | [test/ballfunv/test_isempty.jl](test/ballfunv/test_isempty.jl) | 3 / 1 | 3 / 0 / 0 | Count matched |
| `tests/ballfunv/test_isequal.m` | [test/ballfunv/test_isequal.jl](test/ballfunv/test_isequal.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/ballfunv/test_iszero.m` | [test/ballfunv/test_iszero.jl](test/ballfunv/test_iszero.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/ballfunv/test_laplacian.m` | [test/ballfunv/test_laplacian.jl](test/ballfunv/test_laplacian.jl) | 2 / 1 | 2 / 0 / 0 | Count matched |
| `tests/ballfunv/test_minus.m` | [test/ballfunv/test_minus.jl](test/ballfunv/test_minus.jl) | 2 / 1 | 2 / 0 / 0 | Count matched |
| `tests/ballfunv/test_mrdivide.m` | [test/ballfunv/test_mrdivide.jl](test/ballfunv/test_mrdivide.jl) | 3 / 1 | 3 / 0 / 0 | Count matched |
| `tests/ballfunv/test_mtimes.m` | [test/ballfunv/test_mtimes.jl](test/ballfunv/test_mtimes.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/ballfunv/test_norm.m` | [test/ballfunv/test_norm.jl](test/ballfunv/test_norm.jl) | 1 / 1 | 1 / 0 / 0 | Count matched |
| `tests/ballfunv/test_plus.m` | [test/ballfunv/test_plus.jl](test/ballfunv/test_plus.jl) | 3 / 1 | 3 / 0 / 0 | Count matched |
| `tests/ballfunv/test_power.m` | [test/ballfunv/test_power.jl](test/ballfunv/test_power.jl) | 3 / 1 | 3 / 0 / 1 | Count matched including the unindexed result |
| `tests/ballfunv/test_real.m` | [test/ballfunv/test_real.jl](test/ballfunv/test_real.jl) | 3 / 1 | 3 / 0 / 0 | Count matched |
| `tests/ballfunv/test_size.m` | [test/ballfunv/test_size.jl](test/ballfunv/test_size.jl) | 1 / 1 | 1 / 0 / 0 | Count matched |
| `tests/ballfunv/test_times.m` | [test/ballfunv/test_times.jl](test/ballfunv/test_times.jl) | 5 / 1 | 5 / 0 / 0 | Count matched |
| `tests/ballfunv/test_uminus.m` | [test/ballfunv/test_uminus.jl](test/ballfunv/test_uminus.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/ballfunv/test_uplus.m` | [test/ballfunv/test_uplus.jl](test/ballfunv/test_uplus.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |

### bndfun

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/bndfun/test_changeMap.m` | [test/bndfun/test_changeMap.jl](test/bndfun/test_changeMap.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/bndfun/test_compose.m` | [test/bndfun/test_compose.jl](test/bndfun/test_compose.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/bndfun/test_constructor.m` | [test/bndfun/test_constructor.jl](test/bndfun/test_constructor.jl) | 9 / 0 | 6 / 0 / 0 | Count matched across 6 distinct indices |
| `tests/bndfun/test_createMap.m` | [test/bndfun/test_createMap.jl](test/bndfun/test_createMap.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/bndfun/test_cumsum.m` | [test/bndfun/test_cumsum.jl](test/bndfun/test_cumsum.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/bndfun/test_diff.m` | [test/bndfun/test_diff.jl](test/bndfun/test_diff.jl) | 16 / 0 | 16 / 0 / 0 | Count matched |
| `tests/bndfun/test_feval.m` | [test/bndfun/test_feval.jl](test/bndfun/test_feval.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |
| `tests/bndfun/test_innerProduct.m` | [test/bndfun/test_innerProduct.jl](test/bndfun/test_innerProduct.jl) | 13 / 0 | 12 / 0 / 0 | Count matched across 12 distinct indices |
| `tests/bndfun/test_mldivide.m` | [test/bndfun/test_mldivide.jl](test/bndfun/test_mldivide.jl) | 7 / 0 | 6 / 0 / 0 | Count matched across 6 distinct indices |
| `tests/bndfun/test_mrdivide.m` | [test/bndfun/test_mrdivide.jl](test/bndfun/test_mrdivide.jl) | 12 / 0 | 9 / 0 / 0 | Count matched across 9 distinct indices |
| `tests/bndfun/test_poly.m` | [test/bndfun/test_poly.jl](test/bndfun/test_poly.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/bndfun/test_qr.m` | [test/bndfun/test_qr.jl](test/bndfun/test_qr.jl) | 11 / 0 | 11 / 0 / 0 | Count matched |
| `tests/bndfun/test_restrict.m` | [test/bndfun/test_restrict.jl](test/bndfun/test_restrict.jl) | 18 / 0 | 15 / 0 / 0 | Count matched across 15 distinct indices |
| `tests/bndfun/test_sum.m` | [test/bndfun/test_sum.jl](test/bndfun/test_sum.jl) | 12 / 0 | 12 / 0 / 0 | Count matched |

### chebfun

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/chebfun/test_aaa.m` | [test/chebfun/test_aaa.jl](test/chebfun/test_aaa.jl) | 42 / 0 | 46 / 0 / 0 | All checks plus regressions for an `erf` expression and constants with and without nodes. |
| `tests/chebfun/test_aaatrig.m` | [test/chebfun/test_aaatrig.jl](test/chebfun/test_aaatrig.jl) | 24 / 1 | 32 / 0 / 0 | All checks plus regressions for a nested `erf` expression, constants in both forms, and constant numeric samples at two support points. |
| `tests/chebfun/test_abs.m` | [test/chebfun/test_abs.jl](test/chebfun/test_abs.jl) | 44 / 0 | 44 / 0 / 0 | Count matched |
| `tests/chebfun/test_addBreaks.m` | [test/chebfun/test_addBreaks.jl](test/chebfun/test_addBreaks.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun/test_addBreaksAtRoots.m` | [test/chebfun/test_addBreaksAtRoots.jl](test/chebfun/test_addBreaksAtRoots.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun/test_airy.m` | [test/chebfun/test_airy.jl](test/chebfun/test_airy.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebfun/test_all.m` | [test/chebfun/test_all.jl](test/chebfun/test_all.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun/test_and.m` | [test/chebfun/test_and.jl](test/chebfun/test_and.jl) | 14 / 0 | 12 / 0 / 0 | Count matched across 12 distinct indices |
| `tests/chebfun/test_any.m` | [test/chebfun/test_any.jl](test/chebfun/test_any.jl) | 18 / 0 | 17 / 0 / 0 | Both cases assigned to MATLAB index 2 are asserted. Alternative error-path assignments share one Julia check. |
| `tests/chebfun/test_arclength.m` | [test/chebfun/test_arclength.jl](test/chebfun/test_arclength.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun/test_assignColumns.m` | [test/chebfun/test_assignColumns.jl](test/chebfun/test_assignColumns.jl) | 18 / 0 | 15 / 0 / 0 | All 15 cases per orientation are represented. The three error cases each have two MATLAB assignment paths. |
| `tests/chebfun/test_atan2.m` | [test/chebfun/test_atan2.jl](test/chebfun/test_atan2.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun/test_besselh.m` | [test/chebfun/test_besselh.jl](test/chebfun/test_besselh.jl) | 13 / 0 | 12 / 0 / 0 | Count matched across 12 distinct indices |
| `tests/chebfun/test_besselj.m` | [test/chebfun/test_besselj.jl](test/chebfun/test_besselj.jl) | 10 / 0 | 9 / 0 / 0 | Count matched across 9 distinct indices |
| `tests/chebfun/test_besselyk.m` | [test/chebfun/test_besselyk.jl](test/chebfun/test_besselyk.jl) | 9 / 0 | 8 / 0 / 0 | All 16 runtime checks are represented. Each function's alternative error-path assignments share one Julia check. |
| `tests/chebfun/test_bvp4c.m` | [test/chebfun/test_bvp4c.jl](test/chebfun/test_bvp4c.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun/test_bvp5c.m` | [test/chebfun/test_bvp5c.jl](test/chebfun/test_bvp5c.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun/test_cell2quasi.m` | [test/chebfun/test_cell2quasi.jl](test/chebfun/test_cell2quasi.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebfun/test_cf.m` | [test/chebfun/test_cf.jl](test/chebfun/test_cf.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/chebfun/test_changeTech.m` | [test/chebfun/test_changeTech.jl](test/chebfun/test_changeTech.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebfun/test_chebcoeffs.m` | [test/chebfun/test_chebcoeffs.jl](test/chebfun/test_chebcoeffs.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/chebfun/test_chebfun_lu.m` | [test/chebfun/test_chebfun_lu.jl](test/chebfun/test_chebfun_lu.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/chebfun/test_chebpade.m` | [test/chebfun/test_chebpade.jl](test/chebfun/test_chebpade.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun/test_chebpoly.m` | [test/chebfun/test_chebpoly.jl](test/chebfun/test_chebpoly.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/chebfun/test_circconv.m` | [test/chebfun/test_circconv.jl](test/chebfun/test_circconv.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebfun/test_complex.m` | [test/chebfun/test_complex.jl](test/chebfun/test_complex.jl) | 14 / 0 | 12 / 0 / 0 | Count matched across 12 distinct indices |
| `tests/chebfun/test_compose_binary.m` | [test/chebfun/test_compose_binary.jl](test/chebfun/test_compose_binary.jl) | 12 / 1 | 11 / 0 / 0 | Checks 1–6 and 10–11 each have one assertion. Checks 7–9 unpack the three helper results. The helper assignments also appear in the MATLAB site count. |
| `tests/chebfun/test_compose_chebfuns.m` | [test/chebfun/test_compose_chebfuns.jl](test/chebfun/test_compose_chebfuns.jl) | 32 / 2 | 32 / 1 / 1 | Check 28 is broken due to Chebfun3 fiber QR parity. |
| `tests/chebfun/test_compose_unary.m` | [test/chebfun/test_compose_unary.jl](test/chebfun/test_compose_unary.jl) | 12 / 2 | 12 / 0 / 0 | Count matched |
| `tests/chebfun/test_constructor_basic.m` | [test/chebfun/test_constructor_basic.jl](test/chebfun/test_constructor_basic.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/chebfun/test_constructor_basic_periodic.m` | [test/chebfun/test_constructor_basic_periodic.jl](test/chebfun/test_constructor_basic_periodic.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun/test_constructor_equi.m` | [test/chebfun/test_constructor_equi.jl](test/chebfun/test_constructor_equi.jl) | 12 / 0 | 11 / 0 / 0 | Count matched across 11 distinct indices |
| `tests/chebfun/test_constructor_inputs.m` | [test/chebfun/test_constructor_inputs.jl](test/chebfun/test_constructor_inputs.jl) | 32 / 0 | 31 / 0 / 0 | Both scenarios assigned to MATLAB index 13 are asserted. The alternative success and failure branches for check 25 share one Julia assertion. |
| `tests/chebfun/test_constructor_inputs_periodic.m` | [test/chebfun/test_constructor_inputs_periodic.jl](test/chebfun/test_constructor_inputs_periodic.jl) | 10 / 0 | 8 / 0 / 0 | Count matched across 8 distinct indices |
| `tests/chebfun/test_constructor_singfun.m` | [test/chebfun/test_constructor_singfun.jl](test/chebfun/test_constructor_singfun.jl) | 17 / 0 | 17 / 0 / 0 | Count matched |
| `tests/chebfun/test_constructor_splitting.m` | [test/chebfun/test_constructor_splitting.jl](test/chebfun/test_constructor_splitting.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |
| `tests/chebfun/test_constructor_turbo.m` | [test/chebfun/test_constructor_turbo.jl](test/chebfun/test_constructor_turbo.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/chebfun/test_constructor_unbndfun.m` | [test/chebfun/test_constructor_unbndfun.jl](test/chebfun/test_constructor_unbndfun.jl) | 15 / 0 | 15 / 0 / 0 | Count matched |
| `tests/chebfun/test_conv.m` | [test/chebfun/test_conv.jl](test/chebfun/test_conv.jl) | 22 / 0 | 21 / 0 / 0 | Count matched across 21 distinct indices |
| `tests/chebfun/test_cov.m` | [test/chebfun/test_cov.jl](test/chebfun/test_cov.jl) | 12 / 0 | 10 / 0 / 0 | Count matched across 10 distinct indices |
| `tests/chebfun/test_cummax.m` | [test/chebfun/test_cummax.jl](test/chebfun/test_cummax.jl) | 6 / 0 | 5 / 0 / 0 | Count matched across 5 distinct indices |
| `tests/chebfun/test_cummin.m` | [test/chebfun/test_cummin.jl](test/chebfun/test_cummin.jl) | 6 / 0 | 5 / 0 / 0 | Count matched across 5 distinct indices |
| `tests/chebfun/test_cumsum.m` | [test/chebfun/test_cumsum.jl](test/chebfun/test_cumsum.jl) | 30 / 0 | 27 / 0 / 0 | Checks 1–17, 20–21, 24–25, and 28–30 are individual. Each of 18–19, 22–23, and 26–27 shares an assertion. Check 11 reduces three interval checks. |
| `tests/chebfun/test_dct.m` | [test/chebfun/test_dct.jl](test/chebfun/test_dct.jl) | 18 / 0 | 11 / 0 / 0 | Check count differs because the Julia loops group inverse transforms. The forward, inverse and complex cases are present. |
| `tests/chebfun/test_defineInterval.m` | [test/chebfun/test_defineInterval.jl](test/chebfun/test_defineInterval.jl) | 17 / 0 | 22 / 0 / 0 | Julia separates domain and error predicates that MATLAB combines into a single result. |
| `tests/chebfun/test_definePoint.m` | [test/chebfun/test_definePoint.jl](test/chebfun/test_definePoint.jl) | 13 / 0 | 19 / 0 / 0 | Julia separates domain, point value and storage predicates that MATLAB combines into a single result. |
| `tests/chebfun/test_deltaOps.m` | [test/chebfun/test_deltaOps.jl](test/chebfun/test_deltaOps.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun/test_deriv.m` | [test/chebfun/test_deriv.jl](test/chebfun/test_deriv.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/chebfun/test_diag.m` | [test/chebfun/test_diag.jl](test/chebfun/test_diag.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun/test_diff.m` | [test/chebfun/test_diff.jl](test/chebfun/test_diff.jl) | 12 / 0 | 11 / 0 / 0 | Count matched across 11 distinct indices |
| `tests/chebfun/test_dlt.m` | [test/chebfun/test_dlt.jl](test/chebfun/test_dlt.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/chebfun/test_doubleLength.m` | [test/chebfun/test_doubleLength.jl](test/chebfun/test_doubleLength.jl) | 9 / 0 | 7 / 0 / 0 | Count matched across 7 distinct indices |
| `tests/chebfun/test_dst.m` | [test/chebfun/test_dst.jl](test/chebfun/test_dst.jl) | 18 / 0 | 11 / 0 / 0 | Check count differs because the Julia loops group inverse transforms. The forward, inverse and complex cases are present. |
| `tests/chebfun/test_ellipj.m` | [test/chebfun/test_ellipj.jl](test/chebfun/test_ellipj.jl) | 7 / 1 | 7 / 0 / 0 | Count matched |
| `tests/chebfun/test_ellipke.m` | [test/chebfun/test_ellipke.jl](test/chebfun/test_ellipke.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebfun/test_end.m` | [test/chebfun/test_end.jl](test/chebfun/test_end.jl) | 12 / 0 | 12 / 0 / 0 | Count matched |
| `tests/chebfun/test_eq.m` | [test/chebfun/test_eq.jl](test/chebfun/test_eq.jl) | 11 / 0 | 9 / 0 / 0 | The Julia port checks both scenarios assigned to MATLAB index 8. The error branches share one assertion each. |
| `tests/chebfun/test_erfX.m` | [test/chebfun/test_erfX.jl](test/chebfun/test_erfX.jl) | 2 / 1 | 2 / 0 / 0 | Count matched |
| `tests/chebfun/test_exp.m` | [test/chebfun/test_exp.jl](test/chebfun/test_exp.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebfun/test_extractColumns.m` | [test/chebfun/test_extractColumns.jl](test/chebfun/test_extractColumns.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebfun/test_feval.m` | [test/chebfun/test_feval.jl](test/chebfun/test_feval.jl) | 38 / 0 | 35 / 0 / 0 | Count matched across 35 distinct indices |
| `tests/chebfun/test_find.m` | [test/chebfun/test_find.jl](test/chebfun/test_find.jl) | 11 / 0 | 8 / 0 / 0 | Checks 1–4 and 7 are individual. Checks 5–6 share an assertion. Checks 8–9 each cover both try/catch outcomes by checking the error identifier. |
| `tests/chebfun/test_fix.m` | [test/chebfun/test_fix.jl](test/chebfun/test_fix.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/chebfun/test_fliplr.m` | [test/chebfun/test_fliplr.jl](test/chebfun/test_fliplr.jl) | 11 / 0 | 11 / 0 / 0 | Count matched |
| `tests/chebfun/test_flipud.m` | [test/chebfun/test_flipud.jl](test/chebfun/test_flipud.jl) | 11 / 0 | 11 / 0 / 0 | Count matched |
| `tests/chebfun/test_floor.m` | [test/chebfun/test_floor.jl](test/chebfun/test_floor.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/chebfun/test_fracCalc.m` | [test/chebfun/test_fracCalc.jl](test/chebfun/test_fracCalc.jl) | 0 / 1 | 6 / 0 / 0 | Julia checks all seven error/tolerance pairs from the final vector comparison. The two polynomial cases share an assertion site in a loop. |
| `tests/chebfun/test_fred.m` | [test/chebfun/test_fred.jl](test/chebfun/test_fred.jl) | 4 / 0 | 2 / 0 / 0 | The two numerical checks share one assertion. The second assertion covers the success and failure paths for the third argument. |
| `tests/chebfun/test_get.m` | [test/chebfun/test_get.jl](test/chebfun/test_get.jl) | 38 / 0 | 38 / 0 / 0 | Count matched |
| `tests/chebfun/test_getValuesAtBreakpoints.m` | [test/chebfun/test_getValuesAtBreakpoints.jl](test/chebfun/test_getValuesAtBreakpoints.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun/test_gmres.m` | [test/chebfun/test_gmres.jl](test/chebfun/test_gmres.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun/test_horzcat.m` | [test/chebfun/test_horzcat.jl](test/chebfun/test_horzcat.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/chebfun/test_hypot.m` | [test/chebfun/test_hypot.jl](test/chebfun/test_hypot.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun/test_idlt.m` | [test/chebfun/test_idlt.jl](test/chebfun/test_idlt.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/chebfun/test_imag.m` | [test/chebfun/test_imag.jl](test/chebfun/test_imag.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun/test_innerProduct.m` | [test/chebfun/test_innerProduct.jl](test/chebfun/test_innerProduct.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/chebfun/test_interp1.m` | [test/chebfun/test_interp1.jl](test/chebfun/test_interp1.jl) | 35 / 0 | 35 / 0 / 0 | Count matched |
| `tests/chebfun/test_inv.m` | [test/chebfun/test_inv.jl](test/chebfun/test_inv.jl) | 10 / 0 | 8 / 0 / 0 | Multiple paths assign the non-monotonic error result in MATLAB. Julia checks the outcome once. |
| `tests/chebfun/test_isempty.m` | [test/chebfun/test_isempty.jl](test/chebfun/test_isempty.jl) | 13 / 0 | 13 / 0 / 0 | Count matched |
| `tests/chebfun/test_isequal.m` | [test/chebfun/test_isequal.jl](test/chebfun/test_isequal.jl) | 12 / 0 | 12 / 0 / 0 | Count matched |
| `tests/chebfun/test_isfinite.m` | [test/chebfun/test_isfinite.jl](test/chebfun/test_isfinite.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun/test_isinf.m` | [test/chebfun/test_isinf.jl](test/chebfun/test_isinf.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun/test_isnan.m` | [test/chebfun/test_isnan.jl](test/chebfun/test_isnan.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/chebfun/test_iszero.m` | [test/chebfun/test_iszero.jl](test/chebfun/test_iszero.jl) | 14 / 0 | 14 / 0 / 0 | Count matched |
| `tests/chebfun/test_ivp.m` | [test/chebfun/test_ivp.jl](test/chebfun/test_ivp.jl) | 12 / 0 | 6 / 4 / 2 | Partial. Four checks need ode78 and ode89. |
| `tests/chebfun/test_jaccoeffs.m` | [test/chebfun/test_jaccoeffs.jl](test/chebfun/test_jaccoeffs.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun/test_join.m` | [test/chebfun/test_join.jl](test/chebfun/test_join.jl) | 10 / 0 | 9 / 0 / 0 | Count matched across 9 distinct indices |
| `tests/chebfun/test_kron.m` | [test/chebfun/test_kron.jl](test/chebfun/test_kron.jl) | 16 / 0 | 1 / 0 / 0 | All 16 checks aggregated under one assertion |
| `tests/chebfun/test_kronOp.m` | [test/chebfun/test_kronOp.jl](test/chebfun/test_kronOp.jl) | 16 / 0 | 4 / 0 / 0 | The 10 numerical results are collected in three scenario checks. Three additional assertions check error identifiers. |
| `tests/chebfun/test_le.m` | [test/chebfun/test_le.jl](test/chebfun/test_le.jl) | 12 / 0 | 10 / 0 / 0 | Count matched across 10 distinct indices |
| `tests/chebfun/test_legcoeffs.m` | [test/chebfun/test_legcoeffs.jl](test/chebfun/test_legcoeffs.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun/test_log.m` | [test/chebfun/test_log.jl](test/chebfun/test_log.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebfun/test_logical.m` | [test/chebfun/test_logical.jl](test/chebfun/test_logical.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/chebfun/test_lt.m` | [test/chebfun/test_lt.jl](test/chebfun/test_lt.jl) | 12 / 0 | 10 / 0 / 0 | Count matched across 10 distinct indices |
| `tests/chebfun/test_mat2cell.m` | [test/chebfun/test_mat2cell.jl](test/chebfun/test_mat2cell.jl) | 24 / 0 | 18 / 0 / 0 | The empty case and remaining array-valued, quasimatrix and error cases are represented. MATLAB assigns two empty results and two outcomes per error case. |
| `tests/chebfun/test_max.m` | [test/chebfun/test_max.jl](test/chebfun/test_max.jl) | 25 / 0 | 23 / 0 / 0 | Count matched across 23 distinct indices |
| `tests/chebfun/test_mean.m` | [test/chebfun/test_mean.jl](test/chebfun/test_mean.jl) | 18 / 0 | 18 / 0 / 0 | Count matched |
| `tests/chebfun/test_merge.m` | [test/chebfun/test_merge.jl](test/chebfun/test_merge.jl) | 14 / 0 | 14 / 0 / 0 | Count matched |
| `tests/chebfun/test_min.m` | [test/chebfun/test_min.jl](test/chebfun/test_min.jl) | 23 / 0 | 21 / 0 / 0 | Count matched across 21 distinct indices |
| `tests/chebfun/test_minandmax.m` | [test/chebfun/test_minandmax.jl](test/chebfun/test_minandmax.jl) | 14 / 0 | 14 / 0 / 0 | Count matched |
| `tests/chebfun/test_minus.m` | [test/chebfun/test_minus.jl](test/chebfun/test_minus.jl) | 13 / 0 | 15 / 0 / 1 | Partial. MATLAB-specific integer/error check 15 is skipped. |
| `tests/chebfun/test_mldivide.m` | [test/chebfun/test_mldivide.jl](test/chebfun/test_mldivide.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/chebfun/test_mrdivide.m` | [test/chebfun/test_mrdivide.jl](test/chebfun/test_mrdivide.jl) | 11 / 0 | 10 / 0 / 0 | Count matched across 10 distinct indices |
| `tests/chebfun/test_mtimes.m` | [test/chebfun/test_mtimes.jl](test/chebfun/test_mtimes.jl) | 80 / 0 | 79 / 0 / 1 | Count matched |
| `tests/chebfun/test_ne.m` | [test/chebfun/test_ne.jl](test/chebfun/test_ne.jl) | 12 / 0 | 10 / 0 / 0 | Count matched across 10 distinct indices |
| `tests/chebfun/test_nextpow2.m` | [test/chebfun/test_nextpow2.jl](test/chebfun/test_nextpow2.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebfun/test_nodots.m` | [test/chebfun/test_nodots.jl](test/chebfun/test_nodots.jl) | 14 / 0 | 7 / 0 / 1 | The MATLAB success and failure paths share an assertion for each scenario. Julia also checks equivalent scalar and vectorized handlers. |
| `tests/chebfun/test_norm.m` | [test/chebfun/test_norm.jl](test/chebfun/test_norm.jl) | 41 / 0 | 34 / 0 / 0 | All checks represented, including the unbounded `-Inf` regression at the original tolerance. |
| `tests/chebfun/test_not.m` | [test/chebfun/test_not.jl](test/chebfun/test_not.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/chebfun/test_null.m` | [test/chebfun/test_null.jl](test/chebfun/test_null.jl) | 6 / 0 | 5 / 0 / 0 | Count matched across 5 distinct indices |
| `tests/chebfun/test_or.m` | [test/chebfun/test_or.jl](test/chebfun/test_or.jl) | 14 / 0 | 12 / 0 / 0 | Count matched across 12 distinct indices |
| `tests/chebfun/test_orth.m` | [test/chebfun/test_orth.jl](test/chebfun/test_orth.jl) | 6 / 0 | 5 / 0 / 0 | Count matched across 5 distinct indices |
| `tests/chebfun/test_overlap.m` | [test/chebfun/test_overlap.jl](test/chebfun/test_overlap.jl) | 8 / 0 | 13 / 0 / 0 | Julia separates the domain and sampled-value predicates in the two final cases. |
| `tests/chebfun/test_pchip.m` | [test/chebfun/test_pchip.jl](test/chebfun/test_pchip.jl) | 12 / 0 | 12 / 0 / 0 | Count matched |
| `tests/chebfun/test_permute.m` | [test/chebfun/test_permute.jl](test/chebfun/test_permute.jl) | 6 / 0 | 2 / 0 / 2 | Count matched across 4 distinct indices |
| `tests/chebfun/test_pinv.m` | [test/chebfun/test_pinv.jl](test/chebfun/test_pinv.jl) | 6 / 0 | 5 / 0 / 0 | Count matched across 5 distinct indices |
| `tests/chebfun/test_plus.m` | [test/chebfun/test_plus.jl](test/chebfun/test_plus.jl) | 26 / 0 | 32 / 0 / 1 | Partial. MATLAB-specific integer/error check 15 is skipped. |
| `tests/chebfun/test_points.m` | [test/chebfun/test_points.jl](test/chebfun/test_points.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebfun/test_polyfit.m` | [test/chebfun/test_polyfit.jl](test/chebfun/test_polyfit.jl) | 14 / 0 | 14 / 0 / 0 | Count matched |
| `tests/chebfun/test_polyfitL1.m` | [test/chebfun/test_polyfitL1.jl](test/chebfun/test_polyfitL1.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/chebfun/test_polyval.m` | [test/chebfun/test_polyval.jl](test/chebfun/test_polyval.jl) | 5 / 0 | 4 / 0 / 0 | Count matched across 4 distinct indices |
| `tests/chebfun/test_power.m` | [test/chebfun/test_power.jl](test/chebfun/test_power.jl) | 41 / 0 | 41 / 0 / 0 | Count matched |
| `tests/chebfun/test_prod.m` | [test/chebfun/test_prod.jl](test/chebfun/test_prod.jl) | 18 / 0 | 14 / 0 / 0 | Checks 1–10 are individual. Pairs 11–12, 13–14, 15–16, and 17–18 each combine orientation and numerical error. Check 17 uses the array-valued result as upstream does. |
| `tests/chebfun/test_qr.m` | [test/chebfun/test_qr.jl](test/chebfun/test_qr.jl) | 17 / 0 | 15 / 0 / 0 | Count matched across 15 distinct indices |
| `tests/chebfun/test_range.m` | [test/chebfun/test_range.jl](test/chebfun/test_range.jl) | 11 / 0 | 11 / 0 / 0 | Count matched |
| `tests/chebfun/test_rdivide.m` | [test/chebfun/test_rdivide.jl](test/chebfun/test_rdivide.jl) | 35 / 0 | 29 / 0 / 0 | Checks 1–12 and 14–23 are present. Both error cases at index 13 and all three at 24–26 are asserted individually. The overwritten six-piece expectation at 24 is false in R2025a, which returns ten pieces and a finite vertical scale. Julia checks that result. |
| `tests/chebfun/test_real.m` | [test/chebfun/test_real.jl](test/chebfun/test_real.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun/test_realpow.m` | [test/chebfun/test_realpow.jl](test/chebfun/test_realpow.jl) | 12 / 0 | 8 / 0 / 0 | Count matched across 8 distinct indices |
| `tests/chebfun/test_realsqrt.m` | [test/chebfun/test_realsqrt.jl](test/chebfun/test_realsqrt.jl) | 12 / 0 | 8 / 0 / 0 | Count matched across 8 distinct indices |
| `tests/chebfun/test_removeDeltas.m` | [test/chebfun/test_removeDeltas.jl](test/chebfun/test_removeDeltas.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun/test_repmat.m` | [test/chebfun/test_repmat.jl](test/chebfun/test_repmat.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun/test_residue.m` | [test/chebfun/test_residue.jl](test/chebfun/test_residue.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebfun/test_restrict.m` | [test/chebfun/test_restrict.jl](test/chebfun/test_restrict.jl) | 32 / 1 | 29 / 0 / 0 | Checks 1–29 are present, including the three error cases at 4–6. The unindexed helper result is exercised at 7–23 and checks both domain containment and sampled values. |
| `tests/chebfun/test_roots.m` | [test/chebfun/test_roots.jl](test/chebfun/test_roots.jl) | 19 / 0 | 19 / 0 / 0 | Count matched |
| `tests/chebfun/test_round.m` | [test/chebfun/test_round.jl](test/chebfun/test_round.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun/test_sign.m` | [test/chebfun/test_sign.jl](test/chebfun/test_sign.jl) | 17 / 0 | 17 / 0 / 0 | Count matched |
| `tests/chebfun/test_simplify.m` | [test/chebfun/test_simplify.jl](test/chebfun/test_simplify.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun/test_spline.m` | [test/chebfun/test_spline.jl](test/chebfun/test_spline.jl) | 14 / 0 | 14 / 0 / 0 | Count matched |
| `tests/chebfun/test_splitting_abs.m` | [test/chebfun/test_splitting_abs.jl](test/chebfun/test_splitting_abs.jl) | 6 / 0 | 4 / 0 / 1 | The loop checks both error tolerances at `(j,k+1)` and `(j,k+2)` for each case. The next two blocks cover `j+1` and `j+2`. The final try/catch is one throw assertion. |
| `tests/chebfun/test_sqrt.m` | [test/chebfun/test_sqrt.jl](test/chebfun/test_sqrt.jl) | 11 / 0 | 11 / 0 / 0 | Count matched |
| `tests/chebfun/test_subspace.m` | [test/chebfun/test_subspace.jl](test/chebfun/test_subspace.jl) | 5 / 0 | 4 / 0 / 0 | The two comparisons at each loop iteration share one Julia assertion, as they do in the final MATLAB pass vector. |
| `tests/chebfun/test_subsref.m` | [test/chebfun/test_subsref.jl](test/chebfun/test_subsref.jl) | 36 / 0 | 33 / 0 / 0 | Checks 1–32 are present, including the four error identifiers at 6 and 19–21. Julia adds a bracket-index check next to check 1. |
| `tests/chebfun/test_sum.m` | [test/chebfun/test_sum.jl](test/chebfun/test_sum.jl) | 41 / 0 | 34 / 0 / 2 | Count matched across 36 distinct indices |
| `tests/chebfun/test_svd.m` | [test/chebfun/test_svd.jl](test/chebfun/test_svd.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/chebfun/test_tan.m` | [test/chebfun/test_tan.jl](test/chebfun/test_tan.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebfun/test_times.m` | [test/chebfun/test_times.jl](test/chebfun/test_times.jl) | 25 / 0 | 30 / 0 / 1 | Julia splits MATLAB's paired result-vector assignments and combines the alternate error paths. |
| `tests/chebfun/test_trig.m` | [test/chebfun/test_trig.jl](test/chebfun/test_trig.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebfun/test_trigcasting.m` | [test/chebfun/test_trigcasting.jl](test/chebfun/test_trigcasting.jl) | 22 / 0 | 22 / 0 / 0 | Count matched |
| `tests/chebfun/test_trigcoeffs.m` | [test/chebfun/test_trigcoeffs.jl](test/chebfun/test_trigcoeffs.jl) | 6 / 0 | 5 / 0 / 0 | Count matched across 5 distinct indices |
| `tests/chebfun/test_trigpade.m` | [test/chebfun/test_trigpade.jl](test/chebfun/test_trigpade.jl) | 30 / 0 | 30 / 0 / 0 | Count matched |
| `tests/chebfun/test_trigratinterp.m` | [test/chebfun/test_trigratinterp.jl](test/chebfun/test_trigratinterp.jl) | 24 / 0 | 24 / 0 / 0 | Count matched |
| `tests/chebfun/test_trigremez.m` | [test/chebfun/test_trigremez.jl](test/chebfun/test_trigremez.jl) | 14 / 0 | 14 / 0 / 0 | Count matched |
| `tests/chebfun/test_truncate.m` | [test/chebfun/test_truncate.jl](test/chebfun/test_truncate.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/chebfun/test_tweakDomain.m` | [test/chebfun/test_tweakDomain.jl](test/chebfun/test_tweakDomain.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun/test_ultracoeffs.m` | [test/chebfun/test_ultracoeffs.jl](test/chebfun/test_ultracoeffs.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebfun/test_unwrap.m` | [test/chebfun/test_unwrap.jl](test/chebfun/test_unwrap.jl) | 6 / 0 | 5 / 0 / 0 | Count matched across 5 distinct indices |
| `tests/chebfun/test_var.m` | [test/chebfun/test_var.jl](test/chebfun/test_var.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun/test_vectorCheck.m` | [test/chebfun/test_vectorCheck.jl](test/chebfun/test_vectorCheck.jl) | 12 / 0 | 16 / 0 / 0 | Julia checks both pointwise functions and VecOp handlers where applicable. |
| `tests/chebfun/test_vertcat.m` | [test/chebfun/test_vertcat.jl](test/chebfun/test_vertcat.jl) | 9 / 0 | 8 / 0 / 0 | Both cases assigned to MATLAB index 4 are asserted. Check 6 combines the alternative error paths. |
| `tests/chebfun/test_volt.m` | [test/chebfun/test_volt.jl](test/chebfun/test_volt.jl) | 4 / 0 | 2 / 0 / 0 | The two numerical checks share one assertion. The second assertion covers the success and failure paths for the third argument. |

### chebfun2

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/chebfun2/test_CLA.m` | [test/chebfun2/test_CLA.jl](test/chebfun2/test_CLA.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/chebfun2/test_abs.m` | [test/chebfun2/test_abs.jl](test/chebfun2/test_abs.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebfun2/test_battery.m` | [test/chebfun2/test_battery.jl](test/chebfun2/test_battery.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebfun2/test_biharm.m` | [test/chebfun2/test_biharm.jl](test/chebfun2/test_biharm.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebfun2/test_cdr.m` | [test/chebfun2/test_cdr.jl](test/chebfun2/test_cdr.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun2/test_chebcoeffs2.m` | [test/chebfun2/test_chebcoeffs2.jl](test/chebfun2/test_chebcoeffs2.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun2/test_chebpolyval2.m` | [test/chebfun2/test_chebpolyval2.jl](test/chebfun2/test_chebpolyval2.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun2/test_chebpts2.m` | [test/chebfun2/test_chebpts2.jl](test/chebfun2/test_chebpts2.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun2/test_chol.m` | [test/chebfun2/test_chol.jl](test/chebfun2/test_chol.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/chebfun2/test_coefficients.m` | [test/chebfun2/test_coefficients.jl](test/chebfun2/test_coefficients.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun2/test_complex.m` | [test/chebfun2/test_complex.jl](test/chebfun2/test_complex.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun2/test_composition_operators.m` | [test/chebfun2/test_composition_operators.jl](test/chebfun2/test_composition_operators.jl) | 16 / 0 | 16 / 0 / 0 | Count matched |
| `tests/chebfun2/test_conj.m` | [test/chebfun2/test_conj.jl](test/chebfun2/test_conj.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun2/test_constructor.m` | [test/chebfun2/test_constructor.jl](test/chebfun2/test_constructor.jl) | 13 / 0 | 13 / 0 / 0 | Count matched |
| `tests/chebfun2/test_constructor2.m` | [test/chebfun2/test_constructor2.jl](test/chebfun2/test_constructor2.jl) | 27 / 0 | 27 / 0 / 0 | Count matched |
| `tests/chebfun2/test_ctorsyntax.m` | [test/chebfun2/test_ctorsyntax.jl](test/chebfun2/test_ctorsyntax.jl) | 7 / 0 | 6 / 0 / 0 | Count matched across 6 distinct indices |
| `tests/chebfun2/test_cumsum.m` | [test/chebfun2/test_cumsum.jl](test/chebfun2/test_cumsum.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |
| `tests/chebfun2/test_diag.m` | [test/chebfun2/test_diag.jl](test/chebfun2/test_diag.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/chebfun2/test_diff.m` | [test/chebfun2/test_diff.jl](test/chebfun2/test_diff.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun2/test_divide.m` | [test/chebfun2/test_divide.jl](test/chebfun2/test_divide.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebfun2/test_eig.m` | [test/chebfun2/test_eig.jl](test/chebfun2/test_eig.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun2/test_emptyObjects.m` | [test/chebfun2/test_emptyObjects.jl](test/chebfun2/test_emptyObjects.jl) | 0 / 2 | 1 / 0 / 0 | One Julia assertion checks the outcome of the try/catch. MATLAB assigns success and failure separately. |
| `tests/chebfun2/test_end.m` | [test/chebfun2/test_end.jl](test/chebfun2/test_end.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun2/test_equiOption.m` | [test/chebfun2/test_equiOption.jl](test/chebfun2/test_equiOption.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebfun2/test_feval.m` | [test/chebfun2/test_feval.jl](test/chebfun2/test_feval.jl) | 24 / 0 | 24 / 0 / 0 | Count matched |
| `tests/chebfun2/test_fevalm.m` | [test/chebfun2/test_fevalm.jl](test/chebfun2/test_fevalm.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebfun2/test_gradys_function1.m` | [test/chebfun2/test_gradys_function1.jl](test/chebfun2/test_gradys_function1.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebfun2/test_gradys_function2.m` | [test/chebfun2/test_gradys_function2.jl](test/chebfun2/test_gradys_function2.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebfun2/test_guide.m` | [test/chebfun2/test_guide.jl](test/chebfun2/test_guide.jl) | 23 / 0 | 21 / 2 / 0 | Partial. Checks 9 and 11 need function-handle quad2d. |
| `tests/chebfun2/test_imag.m` | [test/chebfun2/test_imag.jl](test/chebfun2/test_imag.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun2/test_integral.m` | [test/chebfun2/test_integral.jl](test/chebfun2/test_integral.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebfun2/test_integral2.m` | [test/chebfun2/test_integral2.jl](test/chebfun2/test_integral2.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun2/test_integralEqns.m` | [test/chebfun2/test_integralEqns.jl](test/chebfun2/test_integralEqns.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/chebfun2/test_interpaccuracy.m` | [test/chebfun2/test_interpaccuracy.jl](test/chebfun2/test_interpaccuracy.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/chebfun2/test_isPeriodicTech.m` | [test/chebfun2/test_isPeriodicTech.jl](test/chebfun2/test_isPeriodicTech.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun2/test_isequal.m` | [test/chebfun2/test_isequal.jl](test/chebfun2/test_isequal.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun2/test_lu.m` | [test/chebfun2/test_lu.jl](test/chebfun2/test_lu.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun2/test_max.m` | [test/chebfun2/test_max.jl](test/chebfun2/test_max.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/chebfun2/test_mean.m` | [test/chebfun2/test_mean.jl](test/chebfun2/test_mean.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebfun2/test_min.m` | [test/chebfun2/test_min.jl](test/chebfun2/test_min.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/chebfun2/test_minandmax2est.m` | [test/chebfun2/test_minandmax2est.jl](test/chebfun2/test_minandmax2est.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebfun2/test_minus.m` | [test/chebfun2/test_minus.jl](test/chebfun2/test_minus.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebfun2/test_mixed_tech.m` | [test/chebfun2/test_mixed_tech.jl](test/chebfun2/test_mixed_tech.jl) | 23 / 1 | 23 / 0 / 0 | Count matched |
| `tests/chebfun2/test_norm.m` | [test/chebfun2/test_norm.jl](test/chebfun2/test_norm.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |
| `tests/chebfun2/test_ode45.m` | [test/chebfun2/test_ode45.jl](test/chebfun2/test_ode45.jl) | 3 / 0 | 2 / 0 / 0 | Count matched across 2 distinct indices |
| `tests/chebfun2/test_optimization.m` | [test/chebfun2/test_optimization.jl](test/chebfun2/test_optimization.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebfun2/test_padua.m` | [test/chebfun2/test_padua.jl](test/chebfun2/test_padua.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebfun2/test_plus.m` | [test/chebfun2/test_plus.jl](test/chebfun2/test_plus.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/chebfun2/test_poisson.m` | [test/chebfun2/test_poisson.jl](test/chebfun2/test_poisson.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/chebfun2/test_poldec.m` | [test/chebfun2/test_poldec.jl](test/chebfun2/test_poldec.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun2/test_qr.m` | [test/chebfun2/test_qr.jl](test/chebfun2/test_qr.jl) | 17 / 0 | 17 / 0 / 0 | Count matched |
| `tests/chebfun2/test_rank.m` | [test/chebfun2/test_rank.jl](test/chebfun2/test_rank.jl) | 12 / 0 | 6 / 0 / 0 | All six rank checks are present. In MATLAB each conditional assigns the same result index twice. |
| `tests/chebfun2/test_repeatedArithmetic.m` | [test/chebfun2/test_repeatedArithmetic.jl](test/chebfun2/test_repeatedArithmetic.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebfun2/test_restriction.m` | [test/chebfun2/test_restriction.jl](test/chebfun2/test_restriction.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebfun2/test_roots.m` | [test/chebfun2/test_roots.jl](test/chebfun2/test_roots.jl) | 25 / 0 | 25 / 0 / 0 | Count matched |
| `tests/chebfun2/test_roots_syntax.m` | [test/chebfun2/test_roots_syntax.jl](test/chebfun2/test_roots_syntax.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun2/test_scl.m` | [test/chebfun2/test_scl.jl](test/chebfun2/test_scl.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun2/test_squeeze.m` | [test/chebfun2/test_squeeze.jl](test/chebfun2/test_squeeze.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun2/test_std.m` | [test/chebfun2/test_std.jl](test/chebfun2/test_std.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun2/test_subsref.m` | [test/chebfun2/test_subsref.jl](test/chebfun2/test_subsref.jl) | 27 / 0 | 27 / 0 / 0 | Count matched |
| `tests/chebfun2/test_sum.m` | [test/chebfun2/test_sum.jl](test/chebfun2/test_sum.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/chebfun2/test_sumdisk.m` | [test/chebfun2/test_sumdisk.jl](test/chebfun2/test_sumdisk.jl) | 4 / 1 | 4 / 0 / 0 | Count matched |
| `tests/chebfun2/test_techs.m` | [test/chebfun2/test_techs.jl](test/chebfun2/test_techs.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun2/test_times.m` | [test/chebfun2/test_times.jl](test/chebfun2/test_times.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/chebfun2/test_transpose.m` | [test/chebfun2/test_transpose.jl](test/chebfun2/test_transpose.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/chebfun2/test_trig.m` | [test/chebfun2/test_trig.jl](test/chebfun2/test_trig.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/chebfun2/test_uminus.m` | [test/chebfun2/test_uminus.jl](test/chebfun2/test_uminus.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebfun2/test_uplus.m` | [test/chebfun2/test_uplus.jl](test/chebfun2/test_uplus.jl) | 1 / 0 | 2 / 0 / 0 | Both assertions run on each domain, covering the named method and Julia's unary operator. |
| `tests/chebfun2/test_vectoriseFlag.m` | [test/chebfun2/test_vectoriseFlag.jl](test/chebfun2/test_vectoriseFlag.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun2/test_vertcat.m` | [test/chebfun2/test_vertcat.jl](test/chebfun2/test_vertcat.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebfun2/test_zerofunction.m` | [test/chebfun2/test_zerofunction.jl](test/chebfun2/test_zerofunction.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |

### chebfun2v

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/chebfun2v/test_arithmetic.m` | [test/chebfun2v/test_arithmetic.jl](test/chebfun2v/test_arithmetic.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_coeffs_vals.m` | [test/chebfun2v/test_coeffs_vals.jl](test/chebfun2v/test_coeffs_vals.jl) | 9 / 1 | 9 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_compose.m` | [test/chebfun2v/test_compose.jl](test/chebfun2v/test_compose.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_conj.m` | [test/chebfun2v/test_conj.jl](test/chebfun2v/test_conj.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_constructor.m` | [test/chebfun2v/test_constructor.jl](test/chebfun2v/test_constructor.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_constructor2.m` | [test/chebfun2v/test_constructor2.jl](test/chebfun2v/test_constructor2.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_cross.m` | [test/chebfun2v/test_cross.jl](test/chebfun2v/test_cross.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_curl.m` | [test/chebfun2v/test_curl.jl](test/chebfun2v/test_curl.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_divergence.m` | [test/chebfun2v/test_divergence.jl](test/chebfun2v/test_divergence.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_divgrad.m` | [test/chebfun2v/test_divgrad.jl](test/chebfun2v/test_divgrad.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_dot.m` | [test/chebfun2v/test_dot.jl](test/chebfun2v/test_dot.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_empty.m` | [test/chebfun2v/test_empty.jl](test/chebfun2v/test_empty.jl) | 0 / 2 | 1 / 0 / 0 | One Julia assertion checks the outcome of the try/catch. MATLAB assigns success and failure separately. |
| `tests/chebfun2v/test_imag.m` | [test/chebfun2v/test_imag.jl](test/chebfun2v/test_imag.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_integral.m` | [test/chebfun2v/test_integral.jl](test/chebfun2v/test_integral.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_isPeriodicTech.m` | [test/chebfun2v/test_isPeriodicTech.jl](test/chebfun2v/test_isPeriodicTech.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_isreal.m` | [test/chebfun2v/test_isreal.jl](test/chebfun2v/test_isreal.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_jacobian.m` | [test/chebfun2v/test_jacobian.jl](test/chebfun2v/test_jacobian.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_laplacian.m` | [test/chebfun2v/test_laplacian.jl](test/chebfun2v/test_laplacian.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_minandmax2est.m` | [test/chebfun2v/test_minandmax2est.jl](test/chebfun2v/test_minandmax2est.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_real.m` | [test/chebfun2v/test_real.jl](test/chebfun2v/test_real.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_roots01.m` | [test/chebfun2v/test_roots01.jl](test/chebfun2v/test_roots01.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_roots02.m` | [test/chebfun2v/test_roots02.jl](test/chebfun2v/test_roots02.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_roots03.m` | [test/chebfun2v/test_roots03.jl](test/chebfun2v/test_roots03.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_roots04.m` | [test/chebfun2v/test_roots04.jl](test/chebfun2v/test_roots04.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_roots05.m` | [test/chebfun2v/test_roots05.jl](test/chebfun2v/test_roots05.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_roots06.m` | [test/chebfun2v/test_roots06.jl](test/chebfun2v/test_roots06.jl) | 9 / 0 | 8 / 0 / 0 | All eight numerical checks are present. The skipped MATLAB branch assigns a range of indices already represented. |
| `tests/chebfun2v/test_roots07.m` | [test/chebfun2v/test_roots07.jl](test/chebfun2v/test_roots07.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_roots08.m` | [test/chebfun2v/test_roots08.jl](test/chebfun2v/test_roots08.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_roots09.m` | [test/chebfun2v/test_roots09.jl](test/chebfun2v/test_roots09.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_roots10.m` | [test/chebfun2v/test_roots10.jl](test/chebfun2v/test_roots10.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_roots_slow.m` | [test/chebfun2v/test_roots_slow.jl](test/chebfun2v/test_roots_slow.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_roots_syntax.m` | [test/chebfun2v/test_roots_syntax.jl](test/chebfun2v/test_roots_syntax.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_size.m` | [test/chebfun2v/test_size.jl](test/chebfun2v/test_size.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_subsref.m` | [test/chebfun2v/test_subsref.jl](test/chebfun2v/test_subsref.jl) | 19 / 0 | 19 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_syntax.m` | [test/chebfun2v/test_syntax.jl](test/chebfun2v/test_syntax.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_threecomponents.m` | [test/chebfun2v/test_threecomponents.jl](test/chebfun2v/test_threecomponents.jl) | 22 / 0 | 21 / 0 / 1 | Count matched |
| `tests/chebfun2v/test_times.m` | [test/chebfun2v/test_times.jl](test/chebfun2v/test_times.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |
| `tests/chebfun2v/test_twocomponents.m` | [test/chebfun2v/test_twocomponents.jl](test/chebfun2v/test_twocomponents.jl) | 19 / 0 | 18 / 0 / 1 | Count matched |
| `tests/chebfun2v/test_vertcat.m` | [test/chebfun2v/test_vertcat.jl](test/chebfun2v/test_vertcat.jl) | 14 / 0 | 7 / 0 / 0 | Seven assertions run for two domains and cover all 14 checks. |

### chebfun3

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/chebfun3/test_abs.m` | [test/chebfun3/test_abs.jl](test/chebfun3/test_abs.jl) | 5 / 0 | 4 / 0 / 1 | Count matched |
| `tests/chebfun3/test_battery.m` | [test/chebfun3/test_battery.jl](test/chebfun3/test_battery.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/chebfun3/test_biharm.m` | [test/chebfun3/test_biharm.jl](test/chebfun3/test_biharm.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebfun3/test_chebcoeffs3.m` | [test/chebfun3/test_chebcoeffs3.jl](test/chebfun3/test_chebcoeffs3.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/chebfun3/test_chebfun3f.m` | [test/chebfun3/test_chebfun3f.jl](test/chebfun3/test_chebfun3f.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebfun3/test_chebpolyval3.m` | [test/chebfun3/test_chebpolyval3.jl](test/chebfun3/test_chebpolyval3.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun3/test_chebpts3.m` | [test/chebfun3/test_chebpts3.jl](test/chebfun3/test_chebpts3.jl) | 12 / 0 | 12 / 0 / 0 | Count matched |
| `tests/chebfun3/test_coefficients.m` | [test/chebfun3/test_coefficients.jl](test/chebfun3/test_coefficients.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun3/test_complex.m` | [test/chebfun3/test_complex.jl](test/chebfun3/test_complex.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebfun3/test_compose.m` | [test/chebfun3/test_compose.jl](test/chebfun3/test_compose.jl) | 35 / 0 | 13 / 0 / 0 | All 35 checks are represented. Six groups of four run in a loop, and two assertion sites each combine a pair of predicates. |
| `tests/chebfun3/test_conj.m` | [test/chebfun3/test_conj.jl](test/chebfun3/test_conj.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun3/test_constructor.m` | [test/chebfun3/test_constructor.jl](test/chebfun3/test_constructor.jl) | 17 / 0 | 17 / 0 / 0 | Count matched |
| `tests/chebfun3/test_constructor2.m` | [test/chebfun3/test_constructor2.jl](test/chebfun3/test_constructor2.jl) | 20 / 0 | 19 / 0 / 0 | Count matched across 19 distinct indices |
| `tests/chebfun3/test_construnctorsyntax.m` | [test/chebfun3/test_construnctorsyntax.jl](test/chebfun3/test_construnctorsyntax.jl) | 16 / 0 | 14 / 0 / 0 | Count matched across 14 distinct indices |
| `tests/chebfun3/test_cumsum.m` | [test/chebfun3/test_cumsum.jl](test/chebfun3/test_cumsum.jl) | 27 / 0 | 27 / 0 / 0 | Count matched |
| `tests/chebfun3/test_cumsum3.m` | [test/chebfun3/test_cumsum3.jl](test/chebfun3/test_cumsum3.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebfun3/test_diff.m` | [test/chebfun3/test_diff.jl](test/chebfun3/test_diff.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/chebfun3/test_diffx.m` | [test/chebfun3/test_diffx.jl](test/chebfun3/test_diffx.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun3/test_diffy.m` | [test/chebfun3/test_diffy.jl](test/chebfun3/test_diffy.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun3/test_diffz.m` | [test/chebfun3/test_diffz.jl](test/chebfun3/test_diffz.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun3/test_divide.m` | [test/chebfun3/test_divide.jl](test/chebfun3/test_divide.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebfun3/test_domainChck.m` | [test/chebfun3/test_domainChck.jl](test/chebfun3/test_domainChck.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun3/test_domainvolume.m` | [test/chebfun3/test_domainvolume.jl](test/chebfun3/test_domainvolume.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun3/test_emptyObjects.m` | [test/chebfun3/test_emptyObjects.jl](test/chebfun3/test_emptyObjects.jl) | 0 / 2 | 1 / 0 / 0 | One Julia assertion checks the outcome of the try/catch. MATLAB assigns success and failure separately. |
| `tests/chebfun3/test_equiFlag.m` | [test/chebfun3/test_equiFlag.jl](test/chebfun3/test_equiFlag.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebfun3/test_feval.m` | [test/chebfun3/test_feval.jl](test/chebfun3/test_feval.jl) | 49 / 0 | 40 / 0 / 0 | All 49 check sites are represented. Three loops cover 12 slice/rank cases at three Julia assertion sites. |
| `tests/chebfun3/test_fevalt.m` | [test/chebfun3/test_fevalt.jl](test/chebfun3/test_fevalt.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun3/test_fold_unfold.m` | [test/chebfun3/test_fold_unfold.jl](test/chebfun3/test_fold_unfold.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun3/test_get.m` | [test/chebfun3/test_get.jl](test/chebfun3/test_get.jl) | 5 / 0 | 6 / 0 / 0 | The five MATLAB property checks are followed by one Julia check of the named getter. |
| `tests/chebfun3/test_gradient.m` | [test/chebfun3/test_gradient.jl](test/chebfun3/test_gradient.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebfun3/test_guide.m` | [test/chebfun3/test_guide.jl](test/chebfun3/test_guide.jl) | 19 / 0 | 19 / 0 / 0 | Count matched |
| `tests/chebfun3/test_hosvd.m` | [test/chebfun3/test_hosvd.jl](test/chebfun3/test_hosvd.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/chebfun3/test_imag.m` | [test/chebfun3/test_imag.jl](test/chebfun3/test_imag.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun3/test_integral.m` | [test/chebfun3/test_integral.jl](test/chebfun3/test_integral.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun3/test_integral2.m` | [test/chebfun3/test_integral2.jl](test/chebfun3/test_integral2.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebfun3/test_integral3.m` | [test/chebfun3/test_integral3.jl](test/chebfun3/test_integral3.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun3/test_isPeriodicTech.m` | [test/chebfun3/test_isPeriodicTech.jl](test/chebfun3/test_isPeriodicTech.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebfun3/test_isequal.m` | [test/chebfun3/test_isequal.jl](test/chebfun3/test_isequal.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun3/test_isreal.m` | [test/chebfun3/test_isreal.jl](test/chebfun3/test_isreal.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun3/test_iszero.m` | [test/chebfun3/test_iszero.jl](test/chebfun3/test_iszero.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebfun3/test_laplacian.m` | [test/chebfun3/test_laplacian.jl](test/chebfun3/test_laplacian.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun3/test_max.m` | [test/chebfun3/test_max.jl](test/chebfun3/test_max.jl) | 5 / 0 | 2 / 0 / 0 | The four maximum cases share one assertion, and the reconstruction is checked separately. |
| `tests/chebfun3/test_max2.m` | [test/chebfun3/test_max2.jl](test/chebfun3/test_max2.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/chebfun3/test_max3.m` | [test/chebfun3/test_max3.jl](test/chebfun3/test_max3.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun3/test_mean.m` | [test/chebfun3/test_mean.jl](test/chebfun3/test_mean.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebfun3/test_mean2.m` | [test/chebfun3/test_mean2.jl](test/chebfun3/test_mean2.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebfun3/test_mean3.m` | [test/chebfun3/test_mean3.jl](test/chebfun3/test_mean3.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun3/test_min.m` | [test/chebfun3/test_min.jl](test/chebfun3/test_min.jl) | 5 / 0 | 2 / 0 / 0 | The four minimum cases share one assertion, and the reconstruction is checked separately. |
| `tests/chebfun3/test_min2.m` | [test/chebfun3/test_min2.jl](test/chebfun3/test_min2.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun3/test_min3.m` | [test/chebfun3/test_min3.jl](test/chebfun3/test_min3.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebfun3/test_minandmax3est.m` | [test/chebfun3/test_minandmax3est.jl](test/chebfun3/test_minandmax3est.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun3/test_minus.m` | [test/chebfun3/test_minus.jl](test/chebfun3/test_minus.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun3/test_mtimes.m` | [test/chebfun3/test_mtimes.jl](test/chebfun3/test_mtimes.jl) | 5 / 0 | 3 / 0 / 1 | Count matched across 4 distinct indices |
| `tests/chebfun3/test_ndf.m` | [test/chebfun3/test_ndf.jl](test/chebfun3/test_ndf.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun3/test_norm.m` | [test/chebfun3/test_norm.jl](test/chebfun3/test_norm.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun3/test_optimization.m` | [test/chebfun3/test_optimization.jl](test/chebfun3/test_optimization.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebfun3/test_permute.m` | [test/chebfun3/test_permute.jl](test/chebfun3/test_permute.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |
| `tests/chebfun3/test_plus.m` | [test/chebfun3/test_plus.jl](test/chebfun3/test_plus.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/chebfun3/test_rank.m` | [test/chebfun3/test_rank.jl](test/chebfun3/test_rank.jl) | 12 / 0 | 6 / 0 / 0 | Count matched across 6 distinct indices |
| `tests/chebfun3/test_repeatedArithmetic.m` | [test/chebfun3/test_repeatedArithmetic.jl](test/chebfun3/test_repeatedArithmetic.jl) | 8 / 0 | 6 / 0 / 0 | The three fiber-dimension cases share a loop with one assertion site. |
| `tests/chebfun3/test_restrict.m` | [test/chebfun3/test_restrict.jl](test/chebfun3/test_restrict.jl) | 11 / 0 | 9 / 0 / 1 | Count matched across 10 distinct indices |
| `tests/chebfun3/test_root.m` | [test/chebfun3/test_root.jl](test/chebfun3/test_root.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun3/test_scl.m` | [test/chebfun3/test_scl.jl](test/chebfun3/test_scl.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun3/test_sin.m` | [test/chebfun3/test_sin.jl](test/chebfun3/test_sin.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/chebfun3/test_squeeze.m` | [test/chebfun3/test_squeeze.jl](test/chebfun3/test_squeeze.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/chebfun3/test_std.m` | [test/chebfun3/test_std.jl](test/chebfun3/test_std.jl) | 4 / 0 | 1 / 0 / 0 | All four standard deviation cases share one assertion. |
| `tests/chebfun3/test_std2.m` | [test/chebfun3/test_std2.jl](test/chebfun3/test_std2.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebfun3/test_std3.m` | [test/chebfun3/test_std3.jl](test/chebfun3/test_std3.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebfun3/test_subsref.m` | [test/chebfun3/test_subsref.jl](test/chebfun3/test_subsref.jl) | 20 / 0 | 18 / 0 / 0 | Count matched across 18 distinct indices |
| `tests/chebfun3/test_sum.m` | [test/chebfun3/test_sum.jl](test/chebfun3/test_sum.jl) | 13 / 0 | 5 / 0 / 0 | All 13 checks are represented. Nine coordinate-plane integration cases run in a loop. |
| `tests/chebfun3/test_sum2.m` | [test/chebfun3/test_sum2.jl](test/chebfun3/test_sum2.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |
| `tests/chebfun3/test_sum3.m` | [test/chebfun3/test_sum3.jl](test/chebfun3/test_sum3.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun3/test_techs.m` | [test/chebfun3/test_techs.jl](test/chebfun3/test_techs.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun3/test_times.m` | [test/chebfun3/test_times.jl](test/chebfun3/test_times.jl) | 9 / 0 | 7 / 0 / 0 | The three multiplication cases with different domains share one assertion site in a loop. |
| `tests/chebfun3/test_trigs.m` | [test/chebfun3/test_trigs.jl](test/chebfun3/test_trigs.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebfun3/test_tucker.m` | [test/chebfun3/test_tucker.jl](test/chebfun3/test_tucker.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun3/test_uminus.m` | [test/chebfun3/test_uminus.jl](test/chebfun3/test_uminus.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebfun3/test_uplus.m` | [test/chebfun3/test_uplus.jl](test/chebfun3/test_uplus.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebfun3/test_vectoriseFlag.m` | [test/chebfun3/test_vectoriseFlag.jl](test/chebfun3/test_vectoriseFlag.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebfun3/test_vertcat.m` | [test/chebfun3/test_vertcat.jl](test/chebfun3/test_vertcat.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebfun3/test_zerofunction.m` | [test/chebfun3/test_zerofunction.jl](test/chebfun3/test_zerofunction.jl) | 4 / 0 | 5 / 0 / 0 | Julia separates the zero-value and output-shape predicates for array evaluation. |

### chebfun3t

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/chebfun3t/test_battery.m` | [test/chebfun3t/test_battery.jl](test/chebfun3t/test_battery.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebfun3t/test_compose.m` | [test/chebfun3t/test_compose.jl](test/chebfun3t/test_compose.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/chebfun3t/test_constructor.m` | [test/chebfun3t/test_constructor.jl](test/chebfun3t/test_constructor.jl) | 10 / 0 | 11 / 0 / 0 | The ten original sites are followed by a mode-by-mode backend check. |
| `tests/chebfun3t/test_feval.m` | [test/chebfun3t/test_feval.jl](test/chebfun3t/test_feval.jl) | 17 / 0 | 17 / 0 / 0 | Count matched |
| `tests/chebfun3t/test_get.m` | [test/chebfun3t/test_get.jl](test/chebfun3t/test_get.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun3t/test_ndf.m` | [test/chebfun3t/test_ndf.jl](test/chebfun3t/test_ndf.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun3t/test_sum3.m` | [test/chebfun3t/test_sum3.jl](test/chebfun3t/test_sum3.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |

### chebfun3v

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/chebfun3v/test_arithmetic.m` | [test/chebfun3v/test_arithmetic.jl](test/chebfun3v/test_arithmetic.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun3v/test_compose.m` | [test/chebfun3v/test_compose.jl](test/chebfun3v/test_compose.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |
| `tests/chebfun3v/test_conj.m` | [test/chebfun3v/test_conj.jl](test/chebfun3v/test_conj.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun3v/test_constructor.m` | [test/chebfun3v/test_constructor.jl](test/chebfun3v/test_constructor.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |
| `tests/chebfun3v/test_constructor2.m` | [test/chebfun3v/test_constructor2.jl](test/chebfun3v/test_constructor2.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebfun3v/test_cross.m` | [test/chebfun3v/test_cross.jl](test/chebfun3v/test_cross.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun3v/test_curl.m` | [test/chebfun3v/test_curl.jl](test/chebfun3v/test_curl.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun3v/test_divergence.m` | [test/chebfun3v/test_divergence.jl](test/chebfun3v/test_divergence.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun3v/test_divgrad.m` | [test/chebfun3v/test_divgrad.jl](test/chebfun3v/test_divgrad.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebfun3v/test_dot.m` | [test/chebfun3v/test_dot.jl](test/chebfun3v/test_dot.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun3v/test_empty.m` | [test/chebfun3v/test_empty.jl](test/chebfun3v/test_empty.jl) | 0 / 2 | 1 / 0 / 0 | One Julia assertion checks the outcome of the try/catch. MATLAB assigns success and failure separately. |
| `tests/chebfun3v/test_imag.m` | [test/chebfun3v/test_imag.jl](test/chebfun3v/test_imag.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun3v/test_integral.m` | [test/chebfun3v/test_integral.jl](test/chebfun3v/test_integral.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun3v/test_integral2.m` | [test/chebfun3v/test_integral2.jl](test/chebfun3v/test_integral2.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebfun3v/test_isPeriodicTech.m` | [test/chebfun3v/test_isPeriodicTech.jl](test/chebfun3v/test_isPeriodicTech.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebfun3v/test_isreal.m` | [test/chebfun3v/test_isreal.jl](test/chebfun3v/test_isreal.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun3v/test_jacobian.m` | [test/chebfun3v/test_jacobian.jl](test/chebfun3v/test_jacobian.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebfun3v/test_laplacian.m` | [test/chebfun3v/test_laplacian.jl](test/chebfun3v/test_laplacian.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebfun3v/test_minandmax3est.m` | [test/chebfun3v/test_minandmax3est.jl](test/chebfun3v/test_minandmax3est.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/chebfun3v/test_real.m` | [test/chebfun3v/test_real.jl](test/chebfun3v/test_real.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun3v/test_root.m` | [test/chebfun3v/test_root.jl](test/chebfun3v/test_root.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun3v/test_size.m` | [test/chebfun3v/test_size.jl](test/chebfun3v/test_size.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebfun3v/test_subsref.m` | [test/chebfun3v/test_subsref.jl](test/chebfun3v/test_subsref.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |
| `tests/chebfun3v/test_syntax.m` | [test/chebfun3v/test_syntax.jl](test/chebfun3v/test_syntax.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebfun3v/test_threecomponents.m` | [test/chebfun3v/test_threecomponents.jl](test/chebfun3v/test_threecomponents.jl) | 20 / 0 | 19 / 0 / 1 | Count matched |
| `tests/chebfun3v/test_times.m` | [test/chebfun3v/test_times.jl](test/chebfun3v/test_times.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |
| `tests/chebfun3v/test_twocomponents.m` | [test/chebfun3v/test_twocomponents.jl](test/chebfun3v/test_twocomponents.jl) | 15 / 0 | 14 / 0 / 1 | Count matched |
| `tests/chebfun3v/test_vertcat.m` | [test/chebfun3v/test_vertcat.jl](test/chebfun3v/test_vertcat.jl) | 14 / 0 | 7 / 0 / 0 | Seven assertions run for two domains and cover all 14 checks. |

### chebmatrix

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/chebmatrix/test_cellfun.m` | [test/chebmatrix/test_cellfun.jl](test/chebmatrix/test_cellfun.jl) | 4 / 0 | 4 / 0 / 1 | Four MATLAB checks plus one Julia mismatch error regression. |
| `tests/chebmatrix/test_changeTech.m` | [test/chebmatrix/test_changeTech.jl](test/chebmatrix/test_changeTech.jl) | 13 / 0 | 13 / 0 / 0 | Count matched |
| `tests/chebmatrix/test_constructor.m` | [test/chebmatrix/test_constructor.jl](test/chebmatrix/test_constructor.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebmatrix/test_deal.m` | [test/chebmatrix/test_deal.jl](test/chebmatrix/test_deal.jl) | 5 / 0 | 4 / 0 / 0 | Count matched across 4 distinct indices |
| `tests/chebmatrix/test_flip.m` | [test/chebmatrix/test_flip.jl](test/chebmatrix/test_flip.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebmatrix/test_isNotMultOrDiff.m` | [test/chebmatrix/test_isNotMultOrDiff.jl](test/chebmatrix/test_isNotMultOrDiff.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/chebmatrix/test_length.m` | [test/chebmatrix/test_length.jl](test/chebmatrix/test_length.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebmatrix/test_matrixOutput.m` | [test/chebmatrix/test_matrixOutput.jl](test/chebmatrix/test_matrixOutput.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/chebmatrix/test_norm.m` | [test/chebmatrix/test_norm.jl](test/chebmatrix/test_norm.jl) | 0 / 1 | 5 / 0 / 0 | The MATLAB error-vector comparison is split into five assertions. |
| `tests/chebmatrix/test_size.m` | [test/chebmatrix/test_size.jl](test/chebmatrix/test_size.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebmatrix/test_subsassgn.m` | [test/chebmatrix/test_subsassgn.jl](test/chebmatrix/test_subsassgn.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebmatrix/test_times.m` | [test/chebmatrix/test_times.jl](test/chebmatrix/test_times.jl) | 4 / 0 | 4 / 0 / 2 | Four MATLAB checks plus two Julia mismatch error regressions. |

### chebop

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/chebop/test_LorenzIVP.m` | [test/chebop/test_LorenzIVP.jl](test/chebop/test_LorenzIVP.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebop/test_adjoint.m` | [test/chebop/test_adjoint.jl](test/chebop/test_adjoint.jl) | 19 / 0 | 19 / 0 / 0 | Count matched |
| `tests/chebop/test_autoVectorize.m` | [test/chebop/test_autoVectorize.jl](test/chebop/test_autoVectorize.jl) | 12 / 0 | 12 / 0 / 0 | Count matched |
| `tests/chebop/test_basic_arithmetic.m` | [test/chebop/test_basic_arithmetic.jl](test/chebop/test_basic_arithmetic.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/chebop/test_bc.m` | [test/chebop/test_bc.jl](test/chebop/test_bc.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebop/test_bcVectorInput.m` | [test/chebop/test_bcVectorInput.jl](test/chebop/test_bcVectorInput.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/chebop/test_bcsyntax.m` | [test/chebop/test_bcsyntax.jl](test/chebop/test_bcsyntax.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebop/test_carrier_C1.m` | [test/chebop/test_carrier_C1.jl](test/chebop/test_carrier_C1.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebop/test_carrier_C2.m` | [test/chebop/test_carrier_C2.jl](test/chebop/test_carrier_C2.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebop/test_carrier_US.m` | [test/chebop/test_carrier_US.jl](test/chebop/test_carrier_US.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebop/test_cellOperator.m` | [test/chebop/test_cellOperator.jl](test/chebop/test_cellOperator.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebop/test_chap21.m` | [test/chebop/test_chap21.jl](test/chebop/test_chap21.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebop/test_cumsum.m` | [test/chebop/test_cumsum.jl](test/chebop/test_cumsum.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebop/test_deflate_bratu.m` | [test/chebop/test_deflate_bratu.jl](test/chebop/test_deflate_bratu.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebop/test_deflate_herceg.m` | [test/chebop/test_deflate_herceg.jl](test/chebop/test_deflate_herceg.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebop/test_deflate_painleve.m` | [test/chebop/test_deflate_painleve.jl](test/chebop/test_deflate_painleve.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebop/test_determineDiscretization.m` | [test/chebop/test_determineDiscretization.jl](test/chebop/test_determineDiscretization.jl) | 12 / 0 | 12 / 0 / 0 | Count matched |
| `tests/chebop/test_diff.m` | [test/chebop/test_diff.jl](test/chebop/test_diff.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebop/test_domain.m` | [test/chebop/test_domain.jl](test/chebop/test_domain.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebop/test_eigs_basic.m` | [test/chebop/test_eigs_basic.jl](test/chebop/test_eigs_basic.jl) | 0 / 1 | 2 / 0 / 0 | The MATLAB eigenvalue and eigenfunction result vectors are checked in a loop. |
| `tests/chebop/test_eigs_drum.m` | [test/chebop/test_eigs_drum.jl](test/chebop/test_eigs_drum.jl) | 0 / 1 | 2 / 0 / 0 | The two elements of the MATLAB error vector are asserted separately. |
| `tests/chebop/test_eigs_foxli.m` | [test/chebop/test_eigs_foxli.jl](test/chebop/test_eigs_foxli.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebop/test_eigs_orrsom.m` | [test/chebop/test_eigs_orrsom.jl](test/chebop/test_eigs_orrsom.jl) | 2 / 1 | 2 / 0 / 0 | Count matched |
| `tests/chebop/test_eigs_periodic.m` | [test/chebop/test_eigs_periodic.jl](test/chebop/test_eigs_periodic.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebop/test_eigs_piecewise.m` | [test/chebop/test_eigs_piecewise.jl](test/chebop/test_eigs_piecewise.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebop/test_eigs_schrodinger.m` | [test/chebop/test_eigs_schrodinger.jl](test/chebop/test_eigs_schrodinger.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebop/test_eigs_system.m` | [test/chebop/test_eigs_system.jl](test/chebop/test_eigs_system.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebop/test_eigs_system2.m` | [test/chebop/test_eigs_system2.jl](test/chebop/test_eigs_system2.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebop/test_ellipjODE.m` | [test/chebop/test_ellipjODE.jl](test/chebop/test_ellipjODE.jl) | 0 / 1 | 2 / 0 / 0 | The two elements of the MATLAB error vector are asserted separately. |
| `tests/chebop/test_exactInitial.m` | [test/chebop/test_exactInitial.jl](test/chebop/test_exactInitial.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebop/test_expm.m` | [test/chebop/test_expm.jl](test/chebop/test_expm.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/chebop/test_feval.m` | [test/chebop/test_feval.jl](test/chebop/test_feval.jl) | 0 / 1 | 1 / 0 / 0 | Both files accumulate the numerical errors and check the resulting vector against the tolerance. |
| `tests/chebop/test_feval2.m` | [test/chebop/test_feval2.jl](test/chebop/test_feval2.jl) | 3 / 3 | 3 / 0 / 0 | Count matched |
| `tests/chebop/test_firstOrderIntegralEqn.m` | [test/chebop/test_firstOrderIntegralEqn.jl](test/chebop/test_firstOrderIntegralEqn.jl) | 1 / 1 | 2 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebop/test_followpath.m` | [test/chebop/test_followpath.jl](test/chebop/test_followpath.jl) | 4 / 1 | 4 / 0 / 0 | Count matched |
| `tests/chebop/test_gmres.m` | [test/chebop/test_gmres.jl](test/chebop/test_gmres.jl) | 7 / 1 | 7 / 0 / 0 | Count matched |
| `tests/chebop/test_initialConditions.m` | [test/chebop/test_initialConditions.jl](test/chebop/test_initialConditions.jl) | 14 / 0 | 14 / 0 / 0 | Count matched |
| `tests/chebop/test_intops.m` | [test/chebop/test_intops.jl](test/chebop/test_intops.jl) | 6 / 1 | 7 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebop/test_ivp.m` | [test/chebop/test_ivp.jl](test/chebop/test_ivp.jl) | 0 / 1 | 3 / 0 / 0 | The upstream error check is present. Julia adds endpoint checks for numeric and functional boundary conditions. |
| `tests/chebop/test_ivp_chebmatrix_syntax.m` | [test/chebop/test_ivp_chebmatrix_syntax.jl](test/chebop/test_ivp_chebmatrix_syntax.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebop/test_jump_scaled.m` | [test/chebop/test_jump_scaled.jl](test/chebop/test_jump_scaled.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebop/test_jumps_manual.m` | [test/chebop/test_jumps_manual.jl](test/chebop/test_jumps_manual.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebop/test_linearInit.m` | [test/chebop/test_linearInit.jl](test/chebop/test_linearInit.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebop/test_linearScalarODEs.m` | [test/chebop/test_linearScalarODEs.jl](test/chebop/test_linearScalarODEs.jl) | 14 / 0 | 14 / 0 / 0 | Count matched |
| `tests/chebop/test_linearSystem1.m` | [test/chebop/test_linearSystem1.jl](test/chebop/test_linearSystem1.jl) | 21 / 0 | 7 / 0 / 0 | All 21 checks are represented. The seven Julia assertion sites each run for three discretizations. |
| `tests/chebop/test_linearSystem2.m` | [test/chebop/test_linearSystem2.jl](test/chebop/test_linearSystem2.jl) | 12 / 0 | 12 / 0 / 0 | Count matched |
| `tests/chebop/test_linearizationDimensions.m` | [test/chebop/test_linearizationDimensions.jl](test/chebop/test_linearizationDimensions.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/chebop/test_linearize.m` | [test/chebop/test_linearize.jl](test/chebop/test_linearize.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebop/test_linearize_init_fails.m` | [test/chebop/test_linearize_init_fails.jl](test/chebop/test_linearize_init_fails.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/chebop/test_manualNewton.m` | [test/chebop/test_manualNewton.jl](test/chebop/test_manualNewton.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebop/test_matrix.m` | [test/chebop/test_matrix.jl](test/chebop/test_matrix.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebop/test_maxnorm.m` | [test/chebop/test_maxnorm.jl](test/chebop/test_maxnorm.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebop/test_minres.m` | [test/chebop/test_minres.jl](test/chebop/test_minres.jl) | 5 / 1 | 5 / 0 / 0 | Count matched |
| `tests/chebop/test_mtimes.m` | [test/chebop/test_mtimes.jl](test/chebop/test_mtimes.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebop/test_multOutputs_simplify.m` | [test/chebop/test_multOutputs_simplify.jl](test/chebop/test_multOutputs_simplify.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebop/test_multipleOutputs.m` | [test/chebop/test_multipleOutputs.jl](test/chebop/test_multipleOutputs.jl) | 16 / 0 | 16 / 0 / 0 | Count matched |
| `tests/chebop/test_nonlinSys1Breaks_C1.m` | [test/chebop/test_nonlinSys1Breaks_C1.jl](test/chebop/test_nonlinSys1Breaks_C1.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebop/test_nonlinSys1Breaks_C2.m` | [test/chebop/test_nonlinSys1Breaks_C2.jl](test/chebop/test_nonlinSys1Breaks_C2.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebop/test_nonlinSys1Breaks_US.m` | [test/chebop/test_nonlinSys1Breaks_US.jl](test/chebop/test_nonlinSys1Breaks_US.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebop/test_nonlinSys1_C1.m` | [test/chebop/test_nonlinSys1_C1.jl](test/chebop/test_nonlinSys1_C1.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebop/test_nonlinSys1_C2.m` | [test/chebop/test_nonlinSys1_C2.jl](test/chebop/test_nonlinSys1_C2.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebop/test_nonlinSys1_US.m` | [test/chebop/test_nonlinSys1_US.jl](test/chebop/test_nonlinSys1_US.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebop/test_nonlinSys2_C1.m` | [test/chebop/test_nonlinSys2_C1.jl](test/chebop/test_nonlinSys2_C1.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebop/test_nonlinSys2_C2.m` | [test/chebop/test_nonlinSys2_C2.jl](test/chebop/test_nonlinSys2_C2.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebop/test_nonlinSys2_US.m` | [test/chebop/test_nonlinSys2_US.jl](test/chebop/test_nonlinSys2_US.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebop/test_nonlinSysDampingBreaks_C1.m` | [test/chebop/test_nonlinSysDampingBreaks_C1.jl](test/chebop/test_nonlinSysDampingBreaks_C1.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebop/test_nonlinSysDampingBreaks_C2.m` | [test/chebop/test_nonlinSysDampingBreaks_C2.jl](test/chebop/test_nonlinSysDampingBreaks_C2.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebop/test_nonlinSysDampingBreaks_US.m` | [test/chebop/test_nonlinSysDampingBreaks_US.jl](test/chebop/test_nonlinSysDampingBreaks_US.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebop/test_nonlinSysDamping_C1.m` | [test/chebop/test_nonlinSysDamping_C1.jl](test/chebop/test_nonlinSysDamping_C1.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebop/test_nonlinSysDamping_C2.m` | [test/chebop/test_nonlinSysDamping_C2.jl](test/chebop/test_nonlinSysDamping_C2.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebop/test_nonlinSysDamping_US.m` | [test/chebop/test_nonlinSysDamping_US.jl](test/chebop/test_nonlinSysDamping_US.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebop/test_null.m` | [test/chebop/test_null.jl](test/chebop/test_null.jl) | 13 / 1 | 13 / 0 / 0 | Count matched |
| `tests/chebop/test_pantograph.m` | [test/chebop/test_pantograph.jl](test/chebop/test_pantograph.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebop/test_paramODE.m` | [test/chebop/test_paramODE.jl](test/chebop/test_paramODE.jl) | 0 / 1 | 2 / 0 / 0 | The two elements of the MATLAB error vector are asserted separately. |
| `tests/chebop/test_paramODE_inBCs.m` | [test/chebop/test_paramODE_inBCs.jl](test/chebop/test_paramODE_inBCs.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebop/test_paramODE_linearization.m` | [test/chebop/test_paramODE_linearization.jl](test/chebop/test_paramODE_linearization.jl) | 16 / 0 | 16 / 0 / 0 | Count matched |
| `tests/chebop/test_paramODE_nonlin_C1.m` | [test/chebop/test_paramODE_nonlin_C1.jl](test/chebop/test_paramODE_nonlin_C1.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebop/test_paramODE_nonlin_C2.m` | [test/chebop/test_paramODE_nonlin_C2.jl](test/chebop/test_paramODE_nonlin_C2.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebop/test_paramODE_nonlin_US.m` | [test/chebop/test_paramODE_nonlin_US.jl](test/chebop/test_paramODE_nonlin_US.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebop/test_pcg.m` | [test/chebop/test_pcg.jl](test/chebop/test_pcg.jl) | 7 / 1 | 7 / 0 / 0 | Count matched |
| `tests/chebop/test_periodic.m` | [test/chebop/test_periodic.jl](test/chebop/test_periodic.jl) | 41 / 0 | 41 / 0 / 0 | Count matched |
| `tests/chebop/test_periodic_nonlin.m` | [test/chebop/test_periodic_nonlin.jl](test/chebop/test_periodic_nonlin.jl) | 13 / 0 | 13 / 0 / 0 | Count matched |
| `tests/chebop/test_periodic_system.m` | [test/chebop/test_periodic_system.jl](test/chebop/test_periodic_system.jl) | 0 / 1 | 2 / 0 / 0 | The MATLAB class and solution-error result vectors are checked in a loop. |
| `tests/chebop/test_promote_functional.m` | [test/chebop/test_promote_functional.jl](test/chebop/test_promote_functional.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |
| `tests/chebop/test_scalarODE.m` | [test/chebop/test_scalarODE.jl](test/chebop/test_scalarODE.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebop/test_scalarODE_breakpoints.m` | [test/chebop/test_scalarODE_breakpoints.jl](test/chebop/test_scalarODE_breakpoints.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebop/test_scalarODE_damping.m` | [test/chebop/test_scalarODE_damping.jl](test/chebop/test_scalarODE_damping.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebop/test_scalarODE_sign.m` | [test/chebop/test_scalarODE_sign.jl](test/chebop/test_scalarODE_sign.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebop/test_shortPulses.m` | [test/chebop/test_shortPulses.jl](test/chebop/test_shortPulses.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebop/test_stringConstructor.m` | [test/chebop/test_stringConstructor.jl](test/chebop/test_stringConstructor.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebop/test_svds.m` | [test/chebop/test_svds.jl](test/chebop/test_svds.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebop/test_system3.m` | [test/chebop/test_system3.jl](test/chebop/test_system3.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebop/test_uminusOp.m` | [test/chebop/test_uminusOp.jl](test/chebop/test_uminusOp.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebop/test_undampedNewton.m` | [test/chebop/test_undampedNewton.jl](test/chebop/test_undampedNewton.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebop/test_vdpIVP.m` | [test/chebop/test_vdpIVP.jl](test/chebop/test_vdpIVP.jl) | 0 / 1 | 2 / 0 / 0 | The two elements of the MATLAB error vector are asserted separately. |
| `tests/chebop/test_vectorizeOp.m` | [test/chebop/test_vectorizeOp.jl](test/chebop/test_vectorizeOp.jl) | 20 / 0 | 46 / 0 / 1 | Rows 1–10 each check exact numerical agreement from column 2. Julia checks callback identity or conversion for column 1, which inspects MATLAB function-handle strings upstream. Additional assertions cover Julia vectorization regressions. |
| `tests/chebop/test_wronskian.m` | [test/chebop/test_wronskian.jl](test/chebop/test_wronskian.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebop/test_zerothOrder.m` | [test/chebop/test_zerothOrder.jl](test/chebop/test_zerothOrder.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |

### chebop2

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/chebop2/test_BartelsStewart.m` | [test/chebop2/test_BartelsStewart.jl](test/chebop2/test_BartelsStewart.jl) | 4 / 0 | 5 / 0 / 0 | Four numerical checks plus one assertion for MATLAB RNG parity. |
| `tests/chebop2/test_adaptivity.m` | [test/chebop2/test_adaptivity.jl](test/chebop2/test_adaptivity.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |
| `tests/chebop2/test_adtest.m` | [test/chebop2/test_adtest.jl](test/chebop2/test_adtest.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/chebop2/test_advectionDiffusion1.m` | [test/chebop2/test_advectionDiffusion1.jl](test/chebop2/test_advectionDiffusion1.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebop2/test_advectionDiffusion2.m` | [test/chebop2/test_advectionDiffusion2.jl](test/chebop2/test_advectionDiffusion2.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebop2/test_backwardsWaveEquation.m` | [test/chebop2/test_backwardsWaveEquation.jl](test/chebop2/test_backwardsWaveEquation.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebop2/test_basicArithmetic.m` | [test/chebop2/test_basicArithmetic.jl](test/chebop2/test_basicArithmetic.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebop2/test_battery.m` | [test/chebop2/test_battery.jl](test/chebop2/test_battery.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/chebop2/test_bc.m` | [test/chebop2/test_bc.jl](test/chebop2/test_bc.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/chebop2/test_construction.m` | [test/chebop2/test_construction.jl](test/chebop2/test_construction.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebop2/test_domain.m` | [test/chebop2/test_domain.jl](test/chebop2/test_domain.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |
| `tests/chebop2/test_eulerTricomi.m` | [test/chebop2/test_eulerTricomi.jl](test/chebop2/test_eulerTricomi.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/chebop2/test_generalVariableCoefficients.m` | [test/chebop2/test_generalVariableCoefficients.jl](test/chebop2/test_generalVariableCoefficients.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebop2/test_heatequation.m` | [test/chebop2/test_heatequation.jl](test/chebop2/test_heatequation.jl) | 4 / 0 | 2 / 0 / 0 | Checks 2 through 4 run in a loop. |
| `tests/chebop2/test_helmholtz.m` | [test/chebop2/test_helmholtz.jl](test/chebop2/test_helmholtz.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebop2/test_linearKDV.m` | [test/chebop2/test_linearKDV.jl](test/chebop2/test_linearKDV.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebop2/test_linearSchrodinger.m` | [test/chebop2/test_linearSchrodinger.jl](test/chebop2/test_linearSchrodinger.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/chebop2/test_neumann.m` | [test/chebop2/test_neumann.jl](test/chebop2/test_neumann.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebop2/test_plus.m` | [test/chebop2/test_plus.jl](test/chebop2/test_plus.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebop2/test_rhs.m` | [test/chebop2/test_rhs.jl](test/chebop2/test_rhs.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebop2/test_rhs2.m` | [test/chebop2/test_rhs2.jl](test/chebop2/test_rhs2.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebop2/test_schrodinger.m` | [test/chebop2/test_schrodinger.jl](test/chebop2/test_schrodinger.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebop2/test_separableFormat.m` | [test/chebop2/test_separableFormat.jl](test/chebop2/test_separableFormat.jl) | 12 / 0 | 12 / 0 / 0 | Count matched |
| `tests/chebop2/test_squarewaveequation.m` | [test/chebop2/test_squarewaveequation.jl](test/chebop2/test_squarewaveequation.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebop2/test_subsref.m` | [test/chebop2/test_subsref.jl](test/chebop2/test_subsref.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/chebop2/test_transport.m` | [test/chebop2/test_transport.jl](test/chebop2/test_transport.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/chebop2/test_univariate.m` | [test/chebop2/test_univariate.jl](test/chebop2/test_univariate.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebop2/test_waveequation.m` | [test/chebop2/test_waveequation.jl](test/chebop2/test_waveequation.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/chebop2/test_weakcornersingularities.m` | [test/chebop2/test_weakcornersingularities.jl](test/chebop2/test_weakcornersingularities.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebop2/test_withoutAD.m` | [test/chebop2/test_withoutAD.jl](test/chebop2/test_withoutAD.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |

### chebpref

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/chebpref/test_chebfunpref.m` | [test/chebpref/test_chebfunpref.jl](test/chebpref/test_chebfunpref.jl) | 28 / 0 | 28 / 0 / 0 | Count matched |
| `tests/chebpref/test_cheboppref.m` | [test/chebpref/test_cheboppref.jl](test/chebpref/test_cheboppref.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |

### chebtech

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/chebtech/test_abs.m` | [test/chebtech/test_abs.jl](test/chebtech/test_abs.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebtech/test_alias.m` | [test/chebtech/test_alias.jl](test/chebtech/test_alias.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/chebtech/test_angles.m` | [test/chebtech/test_angles.jl](test/chebtech/test_angles.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebtech/test_any.m` | [test/chebtech/test_any.jl](test/chebtech/test_any.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebtech/test_assignColumns.m` | [test/chebtech/test_assignColumns.jl](test/chebtech/test_assignColumns.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebtech/test_bary.m` | [test/chebtech/test_bary.jl](test/chebtech/test_bary.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebtech/test_cell2mat.m` | [test/chebtech/test_cell2mat.jl](test/chebtech/test_cell2mat.jl) | 1 / 0 | 2 / 0 / 0 | The single MATLAB assignment at `(n,1)` runs for ChebTech1 and ChebTech2. Julia checks the MATLAB horizontal concatenation and repeats the value assertion for a Julia vector of blocks. |
| `tests/chebtech/test_chebTcoeffs2chebUcoeffs.m` | [test/chebtech/test_chebTcoeffs2chebUcoeffs.jl](test/chebtech/test_chebTcoeffs2chebUcoeffs.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebtech/test_clenshaw.m` | [test/chebtech/test_clenshaw.jl](test/chebtech/test_clenshaw.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/chebtech/test_compose.m` | [test/chebtech/test_compose.jl](test/chebtech/test_compose.jl) | 15 / 0 | 11 / 0 / 0 | Count matched across 11 distinct indices |
| `tests/chebtech/test_conj.m` | [test/chebtech/test_conj.jl](test/chebtech/test_conj.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebtech/test_cumsum.m` | [test/chebtech/test_cumsum.jl](test/chebtech/test_cumsum.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/chebtech/test_diff.m` | [test/chebtech/test_diff.jl](test/chebtech/test_diff.jl) | 16 / 0 | 16 / 0 / 0 | Count matched |
| `tests/chebtech/test_extractBoundaryRoots.m` | [test/chebtech/test_extractBoundaryRoots.jl](test/chebtech/test_extractBoundaryRoots.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/chebtech/test_feval.m` | [test/chebtech/test_feval.jl](test/chebtech/test_feval.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/chebtech/test_fliplr.m` | [test/chebtech/test_fliplr.jl](test/chebtech/test_fliplr.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebtech/test_flipud.m` | [test/chebtech/test_flipud.jl](test/chebtech/test_flipud.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebtech/test_happinessCheck.m` | [test/chebtech/test_happinessCheck.jl](test/chebtech/test_happinessCheck.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |
| `tests/chebtech/test_imag.m` | [test/chebtech/test_imag.jl](test/chebtech/test_imag.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebtech/test_innerProduct.m` | [test/chebtech/test_innerProduct.jl](test/chebtech/test_innerProduct.jl) | 12 / 0 | 11 / 0 / 0 | Count matched across 11 distinct indices |
| `tests/chebtech/test_isempty.m` | [test/chebtech/test_isempty.jl](test/chebtech/test_isempty.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/chebtech/test_isequal.m` | [test/chebtech/test_isequal.jl](test/chebtech/test_isequal.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/chebtech/test_isfinite.m` | [test/chebtech/test_isfinite.jl](test/chebtech/test_isfinite.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebtech/test_isinf.m` | [test/chebtech/test_isinf.jl](test/chebtech/test_isinf.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebtech/test_isnan.m` | [test/chebtech/test_isnan.jl](test/chebtech/test_isnan.jl) | 7 / 0 | 5 / 0 / 0 | Count matched across 5 distinct indices |
| `tests/chebtech/test_isreal.m` | [test/chebtech/test_isreal.jl](test/chebtech/test_isreal.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebtech/test_iszero.m` | [test/chebtech/test_iszero.jl](test/chebtech/test_iszero.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/chebtech/test_legcoeffs.m` | [test/chebtech/test_legcoeffs.jl](test/chebtech/test_legcoeffs.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebtech/test_length.m` | [test/chebtech/test_length.jl](test/chebtech/test_length.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebtech/test_mat2cell.m` | [test/chebtech/test_mat2cell.jl](test/chebtech/test_mat2cell.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebtech/test_max.m` | [test/chebtech/test_max.jl](test/chebtech/test_max.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/chebtech/test_min.m` | [test/chebtech/test_min.jl](test/chebtech/test_min.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/chebtech/test_minandmax.m` | [test/chebtech/test_minandmax.jl](test/chebtech/test_minandmax.jl) | 9 / 0 | 8 / 0 / 0 | Count matched across 8 distinct indices |
| `tests/chebtech/test_minus.m` | [test/chebtech/test_minus.jl](test/chebtech/test_minus.jl) | 17 / 0 | 13 / 0 / 0 | Checks 1–21 are covered per technology. Checks 2–17 are asserted in pairs via the helper results. Check 18 follows the modern MATLAB implicit-expansion branch. |
| `tests/chebtech/test_mldivide.m` | [test/chebtech/test_mldivide.jl](test/chebtech/test_mldivide.jl) | 7 / 0 | 6 / 0 / 0 | Count matched across 6 distinct indices |
| `tests/chebtech/test_mrdivide.m` | [test/chebtech/test_mrdivide.jl](test/chebtech/test_mrdivide.jl) | 12 / 0 | 9 / 0 / 0 | Count matched across 9 distinct indices |
| `tests/chebtech/test_mtimes.m` | [test/chebtech/test_mtimes.jl](test/chebtech/test_mtimes.jl) | 15 / 0 | 12 / 0 / 0 | Count matched across 12 distinct indices |
| `tests/chebtech/test_plus.m` | [test/chebtech/test_plus.jl](test/chebtech/test_plus.jl) | 19 / 0 | 15 / 0 / 0 | Checks 1–23 are covered per technology. Checks 2–17 are asserted in pairs via the helper results. Check 18 follows the modern MATLAB implicit-expansion branch. |
| `tests/chebtech/test_poly.m` | [test/chebtech/test_poly.jl](test/chebtech/test_poly.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/chebtech/test_prolong.m` | [test/chebtech/test_prolong.jl](test/chebtech/test_prolong.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/chebtech/test_qr.m` | [test/chebtech/test_qr.jl](test/chebtech/test_qr.jl) | 14 / 0 | 13 / 0 / 0 | Checks 1–16 are asserted in pairs per technology and method. Checks 17–18 and 20 are individual. Checks 21–22 each assert the predicate MATLAB repeats over four rows. Check 19 is an unconditional success in MATLAB and its orthogonality expression is commented out. |
| `tests/chebtech/test_quadpts.m` | [test/chebtech/test_quadpts.jl](test/chebtech/test_quadpts.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/chebtech/test_rdivide.m` | [test/chebtech/test_rdivide.jl](test/chebtech/test_rdivide.jl) | 17 / 0 | 15 / 0 / 0 | Count matched across 15 distinct indices |
| `tests/chebtech/test_real.m` | [test/chebtech/test_real.jl](test/chebtech/test_real.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebtech/test_restrict.m` | [test/chebtech/test_restrict.jl](test/chebtech/test_restrict.jl) | 15 / 0 | 12 / 0 / 0 | Checks 1–9 and 11 are present per technology. Each error case at 3–5 has one assertion, and both numerical cases assigned to 10 are checked. |
| `tests/chebtech/test_roots.m` | [test/chebtech/test_roots.jl](test/chebtech/test_roots.jl) | 12 / 0 | 12 / 0 / 0 | Count matched |
| `tests/chebtech/test_sample.m` | [test/chebtech/test_sample.jl](test/chebtech/test_sample.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebtech/test_scaleInvariance.m` | [test/chebtech/test_scaleInvariance.jl](test/chebtech/test_scaleInvariance.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebtech/test_sign.m` | [test/chebtech/test_sign.jl](test/chebtech/test_sign.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/chebtech/test_simplify.m` | [test/chebtech/test_simplify.jl](test/chebtech/test_simplify.jl) | 14 / 0 | 14 / 0 / 0 | Count matched |
| `tests/chebtech/test_size.m` | [test/chebtech/test_size.jl](test/chebtech/test_size.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/chebtech/test_sum.m` | [test/chebtech/test_sum.jl](test/chebtech/test_sum.jl) | 11 / 0 | 11 / 0 / 0 | Count matched |
| `tests/chebtech/test_times.m` | [test/chebtech/test_times.jl](test/chebtech/test_times.jl) | 22 / 0 | 23 / 0 / 0 | Checks 1–25 are covered per technology. Pairs 2–3, 4–5, 17–18, and 19–20 share assertions. Check 15 asserts the error identifier. Julia adds two complex-to-real narrowing checks. |
| `tests/chebtech/test_trigcoeffs.m` | [test/chebtech/test_trigcoeffs.jl](test/chebtech/test_trigcoeffs.jl) | 12 / 0 | 12 / 0 / 0 | Count matched |
| `tests/chebtech/test_turbo.m` | [test/chebtech/test_turbo.jl](test/chebtech/test_turbo.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |

### chebtech1

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/chebtech1/test_alias.m` | [test/chebtech1/test_alias.jl](test/chebtech1/test_alias.jl) | 11 / 0 | 11 / 0 / 0 | Count matched |
| `tests/chebtech1/test_chebpts.m` | [test/chebtech1/test_chebpts.jl](test/chebtech1/test_chebpts.jl) | 11 / 0 | 11 / 0 / 0 | Count matched |
| `tests/chebtech1/test_coeffs2vals.m` | [test/chebtech1/test_coeffs2vals.jl](test/chebtech1/test_coeffs2vals.jl) | 14 / 0 | 14 / 0 / 0 | Count matched |
| `tests/chebtech1/test_constructor.m` | [test/chebtech1/test_constructor.jl](test/chebtech1/test_constructor.jl) | 12 / 0 | 9 / 0 / 0 | Count matched across 9 distinct indices |
| `tests/chebtech1/test_extrapolate.m` | [test/chebtech1/test_extrapolate.jl](test/chebtech1/test_extrapolate.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/chebtech1/test_vals2coeffs.m` | [test/chebtech1/test_vals2coeffs.jl](test/chebtech1/test_vals2coeffs.jl) | 14 / 0 | 14 / 0 / 0 | Count matched |

### chebtech2

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/chebtech2/test_alias.m` | [test/chebtech2/test_alias.jl](test/chebtech2/test_alias.jl) | 11 / 0 | 11 / 0 / 0 | Count matched |
| `tests/chebtech2/test_chebpts.m` | [test/chebtech2/test_chebpts.jl](test/chebtech2/test_chebpts.jl) | 11 / 0 | 11 / 0 / 0 | Count matched |
| `tests/chebtech2/test_coeffs2vals.m` | [test/chebtech2/test_coeffs2vals.jl](test/chebtech2/test_coeffs2vals.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/chebtech2/test_constructor.m` | [test/chebtech2/test_constructor.jl](test/chebtech2/test_constructor.jl) | 22 / 0 | 15 / 0 / 0 | Four constructor cases share a loop. Each error or successful-construction case has two assignment paths in MATLAB. |
| `tests/chebtech2/test_extrapolate.m` | [test/chebtech2/test_extrapolate.jl](test/chebtech2/test_extrapolate.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/chebtech2/test_vals2coeffs.m` | [test/chebtech2/test_vals2coeffs.jl](test/chebtech2/test_vals2coeffs.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |

### classicfun

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/classicfun/test_isempty.m` | [test/classicfun/test_isempty.jl](test/classicfun/test_isempty.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/classicfun/test_isequal.m` | [test/classicfun/test_isequal.jl](test/classicfun/test_isequal.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |
| `tests/classicfun/test_mat2cell.m` | [test/classicfun/test_mat2cell.jl](test/classicfun/test_mat2cell.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/classicfun/test_max.m` | [test/classicfun/test_max.jl](test/classicfun/test_max.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/classicfun/test_min.m` | [test/classicfun/test_min.jl](test/classicfun/test_min.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/classicfun/test_minandmax.m` | [test/classicfun/test_minandmax.jl](test/classicfun/test_minandmax.jl) | 11 / 0 | 10 / 0 / 0 | Count matched across 10 distinct indices |
| `tests/classicfun/test_minus.m` | [test/classicfun/test_minus.jl](test/classicfun/test_minus.jl) | 17 / 0 | 14 / 0 / 0 | Checks 1–22 are present. Checks 2–17 are asserted in pairs via the helper results. Check 18 follows the modern MATLAB implicit-expansion branch. |
| `tests/classicfun/test_mtimes.m` | [test/classicfun/test_mtimes.jl](test/classicfun/test_mtimes.jl) | 16 / 0 | 13 / 0 / 0 | Count matched across 13 distinct indices |
| `tests/classicfun/test_plus.m` | [test/classicfun/test_plus.jl](test/classicfun/test_plus.jl) | 18 / 0 | 15 / 0 / 0 | Checks 1–23 are present. Checks 2–17 are asserted in pairs via the helper results. Check 18 follows the modern MATLAB implicit-expansion branch. |
| `tests/classicfun/test_rdivide.m` | [test/classicfun/test_rdivide.jl](test/classicfun/test_rdivide.jl) | 15 / 0 | 15 / 0 / 0 | Count matched |
| `tests/classicfun/test_roots.m` | [test/classicfun/test_roots.jl](test/classicfun/test_roots.jl) | 11 / 0 | 11 / 0 / 0 | Count matched |
| `tests/classicfun/test_times.m` | [test/classicfun/test_times.jl](test/classicfun/test_times.jl) | 23 / 0 | 22 / 0 / 0 | Checks 1–26 are represented. Pairs 2–3, 4–5, and 17–18 share assertions. MATLAB assigns the same error predicate to both 19 and 20 with `checkpos=false`. Check 15 combines the try/catch outcomes. |

### deltafun

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/deltafun/test_anyDelta.m` | [test/deltafun/test_anyDelta.jl](test/deltafun/test_anyDelta.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/deltafun/test_chebcoeffs.m` | [test/deltafun/test_chebcoeffs.jl](test/deltafun/test_chebcoeffs.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/deltafun/test_constructor.m` | [test/deltafun/test_constructor.jl](test/deltafun/test_constructor.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/deltafun/test_conv.m` | [test/deltafun/test_conv.jl](test/deltafun/test_conv.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/deltafun/test_cumsum.m` | [test/deltafun/test_cumsum.jl](test/deltafun/test_cumsum.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/deltafun/test_diff.m` | [test/deltafun/test_diff.jl](test/deltafun/test_diff.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/deltafun/test_feval.m` | [test/deltafun/test_feval.jl](test/deltafun/test_feval.jl) | 16 / 0 | 16 / 0 / 0 | Count matched |
| `tests/deltafun/test_imag.m` | [test/deltafun/test_imag.jl](test/deltafun/test_imag.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/deltafun/test_innerProduct.m` | [test/deltafun/test_innerProduct.jl](test/deltafun/test_innerProduct.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/deltafun/test_isempty.m` | [test/deltafun/test_isempty.jl](test/deltafun/test_isempty.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/deltafun/test_isequal.m` | [test/deltafun/test_isequal.jl](test/deltafun/test_isequal.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/deltafun/test_iszero.m` | [test/deltafun/test_iszero.jl](test/deltafun/test_iszero.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/deltafun/test_minandmax.m` | [test/deltafun/test_minandmax.jl](test/deltafun/test_minandmax.jl) | 13 / 0 | 13 / 0 / 0 | Count matched |
| `tests/deltafun/test_plus.m` | [test/deltafun/test_plus.jl](test/deltafun/test_plus.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/deltafun/test_real.m` | [test/deltafun/test_real.jl](test/deltafun/test_real.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/deltafun/test_restrict.m` | [test/deltafun/test_restrict.jl](test/deltafun/test_restrict.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |
| `tests/deltafun/test_sum.m` | [test/deltafun/test_sum.jl](test/deltafun/test_sum.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/deltafun/test_times.m` | [test/deltafun/test_times.jl](test/deltafun/test_times.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |
| `tests/deltafun/test_zeroDeltaFun.m` | [test/deltafun/test_zeroDeltaFun.jl](test/deltafun/test_zeroDeltaFun.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |

### diskfun

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/diskfun/test_BMCsvd.m` | [test/diskfun/test_BMCsvd.jl](test/diskfun/test_BMCsvd.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/diskfun/test_Poisson.m` | [test/diskfun/test_Poisson.jl](test/diskfun/test_Poisson.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/diskfun/test_abs.m` | [test/diskfun/test_abs.jl](test/diskfun/test_abs.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/diskfun/test_biharm.m` | [test/diskfun/test_biharm.jl](test/diskfun/test_biharm.jl) | 1 / 1 | 1 / 0 / 0 | Count matched |
| `tests/diskfun/test_cdr.m` | [test/diskfun/test_cdr.jl](test/diskfun/test_cdr.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/diskfun/test_coeffs2.m` | [test/diskfun/test_coeffs2.jl](test/diskfun/test_coeffs2.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/diskfun/test_coeffs2diskfun.m` | [test/diskfun/test_coeffs2diskfun.jl](test/diskfun/test_coeffs2diskfun.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/diskfun/test_coeffs2vals_vals2coeffs.m` | [test/diskfun/test_coeffs2vals_vals2coeffs.jl](test/diskfun/test_coeffs2vals_vals2coeffs.jl) | 5 / 1 | 5 / 0 / 0 | Count matched |
| `tests/diskfun/test_composition_operators.m` | [test/diskfun/test_composition_operators.jl](test/diskfun/test_composition_operators.jl) | 11 / 0 | 11 / 0 / 0 | Count matched |
| `tests/diskfun/test_constructor.m` | [test/diskfun/test_constructor.jl](test/diskfun/test_constructor.jl) | 36 / 0 | 36 / 0 / 0 | Count matched |
| `tests/diskfun/test_curl.m` | [test/diskfun/test_curl.jl](test/diskfun/test_curl.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/diskfun/test_diag.m` | [test/diskfun/test_diag.jl](test/diskfun/test_diag.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/diskfun/test_diff.m` | [test/diskfun/test_diff.jl](test/diskfun/test_diff.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/diskfun/test_emptyObjects.m` | [test/diskfun/test_emptyObjects.jl](test/diskfun/test_emptyObjects.jl) | 0 / 2 | 1 / 0 / 0 | One Julia assertion checks the outcome of the try/catch. MATLAB assigns success and failure separately. |
| `tests/diskfun/test_feval.m` | [test/diskfun/test_feval.jl](test/diskfun/test_feval.jl) | 13 / 0 | 13 / 0 / 0 | Count matched |
| `tests/diskfun/test_fevalm.m` | [test/diskfun/test_fevalm.jl](test/diskfun/test_fevalm.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/diskfun/test_flipshiftrotate.m` | [test/diskfun/test_flipshiftrotate.jl](test/diskfun/test_flipshiftrotate.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/diskfun/test_get.m` | [test/diskfun/test_get.jl](test/diskfun/test_get.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/diskfun/test_grad.m` | [test/diskfun/test_grad.jl](test/diskfun/test_grad.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/diskfun/test_harmonic.m` | [test/diskfun/test_harmonic.jl](test/diskfun/test_harmonic.jl) | 11 / 0 | 11 / 0 / 0 | Count matched |
| `tests/diskfun/test_helmholtz.m` | [test/diskfun/test_helmholtz.jl](test/diskfun/test_helmholtz.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/diskfun/test_inherited.m` | [test/diskfun/test_inherited.jl](test/diskfun/test_inherited.jl) | 23 / 0 | 23 / 0 / 0 | Count matched |
| `tests/diskfun/test_integral.m` | [test/diskfun/test_integral.jl](test/diskfun/test_integral.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/diskfun/test_integral2.m` | [test/diskfun/test_integral2.jl](test/diskfun/test_integral2.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/diskfun/test_isempty.m` | [test/diskfun/test_isempty.jl](test/diskfun/test_isempty.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/diskfun/test_iszero.m` | [test/diskfun/test_iszero.jl](test/diskfun/test_iszero.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/diskfun/test_laplacian.m` | [test/diskfun/test_laplacian.jl](test/diskfun/test_laplacian.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/diskfun/test_mean.m` | [test/diskfun/test_mean.jl](test/diskfun/test_mean.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/diskfun/test_median.m` | [test/diskfun/test_median.jl](test/diskfun/test_median.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/diskfun/test_minandmax2est.m` | [test/diskfun/test_minandmax2est.jl](test/diskfun/test_minandmax2est.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/diskfun/test_norm.m` | [test/diskfun/test_norm.jl](test/diskfun/test_norm.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/diskfun/test_optimization.m` | [test/diskfun/test_optimization.jl](test/diskfun/test_optimization.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/diskfun/test_partitionCombine.m` | [test/diskfun/test_partitionCombine.jl](test/diskfun/test_partitionCombine.jl) | 13 / 0 | 13 / 0 / 0 | Count matched |
| `tests/diskfun/test_plus.m` | [test/diskfun/test_plus.jl](test/diskfun/test_plus.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/diskfun/test_power.m` | [test/diskfun/test_power.jl](test/diskfun/test_power.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/diskfun/test_projection.m` | [test/diskfun/test_projection.jl](test/diskfun/test_projection.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/diskfun/test_rank.m` | [test/diskfun/test_rank.jl](test/diskfun/test_rank.jl) | 8 / 0 | 4 / 0 / 0 | Count matched across 4 distinct indices |
| `tests/diskfun/test_roots.m` | [test/diskfun/test_roots.jl](test/diskfun/test_roots.jl) | 8 / 0 | 6 / 0 / 0 | Count matched across 6 distinct indices |
| `tests/diskfun/test_sample.m` | [test/diskfun/test_sample.jl](test/diskfun/test_sample.jl) | 16 / 0 | 10 / 0 / 0 | The even/odd grid cases execute in a loop. |
| `tests/diskfun/test_subsref.m` | [test/diskfun/test_subsref.jl](test/diskfun/test_subsref.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |
| `tests/diskfun/test_sum.m` | [test/diskfun/test_sum.jl](test/diskfun/test_sum.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/diskfun/test_sum2.m` | [test/diskfun/test_sum2.jl](test/diskfun/test_sum2.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/diskfun/test_svd.m` | [test/diskfun/test_svd.jl](test/diskfun/test_svd.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/diskfun/test_times.m` | [test/diskfun/test_times.jl](test/diskfun/test_times.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/diskfun/test_vertcat.m` | [test/diskfun/test_vertcat.jl](test/diskfun/test_vertcat.jl) | 3 / 0 | 1 / 0 / 1 | Count matched across 2 distinct indices |

### diskfunv

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/diskfunv/test_arithmetic.m` | [test/diskfunv/test_arithmetic.jl](test/diskfunv/test_arithmetic.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/diskfunv/test_coeffs_vals.m` | [test/diskfunv/test_coeffs_vals.jl](test/diskfunv/test_coeffs_vals.jl) | 9 / 1 | 9 / 0 / 0 | Count matched |
| `tests/diskfunv/test_compose.m` | [test/diskfunv/test_compose.jl](test/diskfunv/test_compose.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/diskfunv/test_conj_imag_real.m` | [test/diskfunv/test_conj_imag_real.jl](test/diskfunv/test_conj_imag_real.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/diskfunv/test_constructor.m` | [test/diskfunv/test_constructor.jl](test/diskfunv/test_constructor.jl) | 11 / 0 | 11 / 0 / 0 | Count matched |
| `tests/diskfunv/test_cross.m` | [test/diskfunv/test_cross.jl](test/diskfunv/test_cross.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/diskfunv/test_curl.m` | [test/diskfunv/test_curl.jl](test/diskfunv/test_curl.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/diskfunv/test_diff.m` | [test/diskfunv/test_diff.jl](test/diskfunv/test_diff.jl) | 11 / 0 | 11 / 0 / 0 | Count matched |
| `tests/diskfunv/test_div.m` | [test/diskfunv/test_div.jl](test/diskfunv/test_div.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/diskfunv/test_dot.m` | [test/diskfunv/test_dot.jl](test/diskfunv/test_dot.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/diskfunv/test_empty.m` | [test/diskfunv/test_empty.jl](test/diskfunv/test_empty.jl) | 0 / 2 | 1 / 0 / 0 | One Julia assertion checks the outcome of the try/catch. MATLAB assigns success and failure separately. |
| `tests/diskfunv/test_feval.m` | [test/diskfunv/test_feval.jl](test/diskfunv/test_feval.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/diskfunv/test_get.m` | [test/diskfunv/test_get.jl](test/diskfunv/test_get.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/diskfunv/test_jacobian.m` | [test/diskfunv/test_jacobian.jl](test/diskfunv/test_jacobian.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/diskfunv/test_minandmax2est.m` | [test/diskfunv/test_minandmax2est.jl](test/diskfunv/test_minandmax2est.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/diskfunv/test_size.m` | [test/diskfunv/test_size.jl](test/diskfunv/test_size.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/diskfunv/test_subsref.m` | [test/diskfunv/test_subsref.jl](test/diskfunv/test_subsref.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/diskfunv/test_syntax.m` | [test/diskfunv/test_syntax.jl](test/diskfunv/test_syntax.jl) | 2 / 1 | 2 / 0 / 0 | Count matched |
| `tests/diskfunv/test_times_divide.m` | [test/diskfunv/test_times_divide.jl](test/diskfunv/test_times_divide.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |
| `tests/diskfunv/test_transpose.m` | [test/diskfunv/test_transpose.jl](test/diskfunv/test_transpose.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/diskfunv/test_vectorRelations.m` | [test/diskfunv/test_vectorRelations.jl](test/diskfunv/test_vectorRelations.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/diskfunv/test_vertcat.m` | [test/diskfunv/test_vertcat.jl](test/diskfunv/test_vertcat.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/diskfunv/test_vscale.m` | [test/diskfunv/test_vscale.jl](test/diskfunv/test_vscale.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |

### domain

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/domain/test_merge.m` | [test/domain/test_merge.jl](test/domain/test_merge.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/domain/test_poly.m` | [test/domain/test_poly.jl](test/domain/test_poly.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/domain/test_polyfit.m` | [test/domain/test_polyfit.jl](test/domain/test_polyfit.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |

### fun

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/fun/test_detectEdge.m` | [test/fun/test_detectEdge.jl](test/fun/test_detectEdge.jl) | 7 / 0 | 7 / 0 / 0 | All seven active checks are represented. The C1 callback uses `mexp`. |

### functionalBlock

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/functionalBlock/test_isNotMultOrDiff.m` | [test/functionalBlock/test_isNotMultOrDiff.jl](test/functionalBlock/test_isNotMultOrDiff.jl) | 11 / 0 | 11 / 0 / 0 | Count matched |

### linop

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/linop/test_chebmatrix.m` | [test/linop/test_chebmatrix.jl](test/linop/test_chebmatrix.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/linop/test_coeffs.m` | [test/linop/test_coeffs.jl](test/linop/test_coeffs.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/linop/test_concatenation.m` | [test/linop/test_concatenation.jl](test/linop/test_concatenation.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/linop/test_discretization.m` | [test/linop/test_discretization.jl](test/linop/test_discretization.jl) | 0 / 1 | 5 / 0 / 0 | The MATLAB error-vector comparison is present. Four Julia checks cover composition and dense or sparse solves. |
| `tests/linop/test_eigs.m` | [test/linop/test_eigs.jl](test/linop/test_eigs.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/linop/test_eigsGeneralized.m` | [test/linop/test_eigsGeneralized.jl](test/linop/test_eigsGeneralized.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/linop/test_eigsGeneralizedSys.m` | [test/linop/test_eigsGeneralizedSys.jl](test/linop/test_eigsGeneralizedSys.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/linop/test_eigsPiecewise.m` | [test/linop/test_eigsPiecewise.jl](test/linop/test_eigsPiecewise.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/linop/test_eigsRayleigh.m` | [test/linop/test_eigsRayleigh.jl](test/linop/test_eigsRayleigh.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/linop/test_expm.m` | [test/linop/test_expm.jl](test/linop/test_expm.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/linop/test_feval_lr.m` | [test/linop/test_feval_lr.jl](test/linop/test_feval_lr.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/linop/test_fitBCs.m` | [test/linop/test_fitBCs.jl](test/linop/test_fitBCs.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/linop/test_functionForm.m` | [test/linop/test_functionForm.jl](test/linop/test_functionForm.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/linop/test_functionals.m` | [test/linop/test_functionals.jl](test/linop/test_functionals.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/linop/test_integralops.m` | [test/linop/test_integralops.jl](test/linop/test_integralops.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/linop/test_iszero.m` | [test/linop/test_iszero.jl](test/linop/test_iszero.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/linop/test_linearsystems.m` | [test/linop/test_linearsystems.jl](test/linop/test_linearsystems.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/linop/test_linjump.m` | [test/linop/test_linjump.jl](test/linop/test_linjump.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/linop/test_linop.m` | [test/linop/test_linop.jl](test/linop/test_linop.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/linop/test_linopAdjoint.m` | [test/linop/test_linopAdjoint.jl](test/linop/test_linopAdjoint.jl) | 40 / 0 | 40 / 0 / 0 | Count matched |
| `tests/linop/test_mult_op.m` | [test/linop/test_mult_op.jl](test/linop/test_mult_op.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/linop/test_oldschool.m` | [test/linop/test_oldschool.jl](test/linop/test_oldschool.jl) | 9 / 2 | 9 / 0 / 0 | Count matched |
| `tests/linop/test_operarith.m` | [test/linop/test_operarith.jl](test/linop/test_operarith.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/linop/test_periodicbvp.m` | [test/linop/test_periodicbvp.jl](test/linop/test_periodicbvp.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/linop/test_svds.m` | [test/linop/test_svds.jl](test/linop/test_svds.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/linop/test_systemapply.m` | [test/linop/test_systemapply.jl](test/linop/test_systemapply.jl) | 2 / 2 | 4 / 0 / 0 | Two scalar assertions and two vector comparisons cover the four MATLAB assignment sites. |
| `tests/linop/test_times.m` | [test/linop/test_times.jl](test/linop/test_times.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |

### misc

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/misc/test_bary.m` | [test/misc/test_bary.jl](test/misc/test_bary.jl) | 15 / 0 | 14 / 0 / 0 | Count matched across 14 distinct indices |
| `tests/misc/test_besselroots.m` | [test/misc/test_besselroots.jl](test/misc/test_besselroots.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/misc/test_blowup.m` | [test/misc/test_blowup.jl](test/misc/test_blowup.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |
| `tests/misc/test_cheb2jac.m` | [test/misc/test_cheb2jac.jl](test/misc/test_cheb2jac.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/misc/test_cheb2leg.m` | [test/misc/test_cheb2leg.jl](test/misc/test_cheb2leg.jl) | 12 / 0 | 12 / 0 / 0 | Count matched |
| `tests/misc/test_chebpoly.m` | [test/misc/test_chebpoly.jl](test/misc/test_chebpoly.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/misc/test_chebpolyval.m` | [test/misc/test_chebpolyval.jl](test/misc/test_chebpolyval.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/misc/test_chebpolyvalm.m` | [test/misc/test_chebpolyvalm.jl](test/misc/test_chebpolyvalm.jl) | 6 / 0 | 4 / 0 / 0 | Count matched across 4 distinct indices |
| `tests/misc/test_chebvar.m` | [test/misc/test_chebvar.jl](test/misc/test_chebvar.jl) | 3 / 0 | 5 / 0 / 0 | Three MATLAB cases plus two assertions for the Julia-only domain overload. |
| `tests/misc/test_coeffs2vals.m` | [test/misc/test_coeffs2vals.jl](test/misc/test_coeffs2vals.jl) | 20 / 0 | 20 / 0 / 0 | Count matched |
| `tests/misc/test_conformal.m` | [test/misc/test_conformal.jl](test/misc/test_conformal.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/misc/test_conformal2.m` | [test/misc/test_conformal2.jl](test/misc/test_conformal2.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/misc/test_cumsummat.m` | [test/misc/test_cumsummat.jl](test/misc/test_cumsummat.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/misc/test_diffmat.m` | [test/misc/test_diffmat.jl](test/misc/test_diffmat.jl) | 62 / 0 | 40 / 0 / 0 | The 62 MATLAB checks are represented. Three loops group the boundary-value problems, and one groups the six null-space checks. |
| `tests/misc/test_fov.m` | [test/misc/test_fov.jl](test/misc/test_fov.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/misc/test_gpr.m` | [test/misc/test_gpr.jl](test/misc/test_gpr.jl) | 21 / 0 | 21 / 0 / 0 | Count matched |
| `tests/misc/test_hermpoly.m` | [test/misc/test_hermpoly.jl](test/misc/test_hermpoly.jl) | 14 / 0 | 14 / 0 / 0 | Count matched |
| `tests/misc/test_hermpts.m` | [test/misc/test_hermpts.jl](test/misc/test_hermpts.jl) | 16 / 0 | 16 / 0 / 0 | Count matched |
| `tests/misc/test_inufft.m` | [test/misc/test_inufft.jl](test/misc/test_inufft.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/misc/test_isSubset.m` | [test/misc/test_isSubset.jl](test/misc/test_isSubset.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/misc/test_jac2cheb.m` | [test/misc/test_jac2cheb.jl](test/misc/test_jac2cheb.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/misc/test_jac2jac.m` | [test/misc/test_jac2jac.jl](test/misc/test_jac2jac.jl) | 4 / 2 | 4 / 0 / 0 | Count matched |
| `tests/misc/test_jacpoly.m` | [test/misc/test_jacpoly.jl](test/misc/test_jacpoly.jl) | 1 / 1 | 3 / 0 / 0 | Two checks split the initial MATLAB error-vector assignment. The third checks coefficients. |
| `tests/misc/test_jacpts.m` | [test/misc/test_jacpts.jl](test/misc/test_jacpts.jl) | 31 / 0 | 30 / 0 / 0 | All active checks are present. MATLAB sets check 24 unconditionally to true because the large quadrature run is commented out. |
| `tests/misc/test_lagpoly.m` | [test/misc/test_lagpoly.jl](test/misc/test_lagpoly.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/misc/test_lagpts.m` | [test/misc/test_lagpts.jl](test/misc/test_lagpts.jl) | 14 / 0 | 14 / 0 / 0 | Count matched |
| `tests/misc/test_lebesgue.m` | [test/misc/test_lebesgue.jl](test/misc/test_lebesgue.jl) | 13 / 0 | 12 / 0 / 0 | Checks 1–11 are present. Both technology branches for check 7 are present. Check 11 folds the two error outcomes into one assertion. |
| `tests/misc/test_leg2cheb.m` | [test/misc/test_leg2cheb.jl](test/misc/test_leg2cheb.jl) | 14 / 0 | 14 / 0 / 0 | Count matched |
| `tests/misc/test_legpoly.m` | [test/misc/test_legpoly.jl](test/misc/test_legpoly.jl) | 26 / 0 | 26 / 0 / 0 | Count matched |
| `tests/misc/test_legpts.m` | [test/misc/test_legpts.jl](test/misc/test_legpts.jl) | 30 / 0 | 30 / 0 / 0 | Count matched |
| `tests/misc/test_lobpts.m` | [test/misc/test_lobpts.jl](test/misc/test_lobpts.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/misc/test_minimax.m` | [test/misc/test_minimax.jl](test/misc/test_minimax.jl) | 21 / 0 | 26 / 0 / 0 | All 20 distinct checks plus regressions for an `erf` expression and exact polynomial and rational fits to literal and constructed constants. |
| `tests/misc/test_nufft.m` | [test/misc/test_nufft.jl](test/misc/test_nufft.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/misc/test_nufft2.m` | [test/misc/test_nufft2.jl](test/misc/test_nufft2.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/misc/test_padeapprox.m` | [test/misc/test_padeapprox.jl](test/misc/test_padeapprox.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/misc/test_pde15s.m` | [test/misc/test_pde15s.jl](test/misc/test_pde15s.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/misc/test_pswf.m` | [test/misc/test_pswf.jl](test/misc/test_pswf.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/misc/test_pswfpts.m` | [test/misc/test_pswfpts.jl](test/misc/test_pswfpts.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/misc/test_quantumstates.m` | [test/misc/test_quantumstates.jl](test/misc/test_quantumstates.jl) | 4 / 0 | 27 / 0 / 0 | The four numerical MATLAB checks are present. Julia adds tests for additional entry points. |
| `tests/misc/test_radaupts.m` | [test/misc/test_radaupts.jl](test/misc/test_radaupts.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/misc/test_randnfun.m` | [test/misc/test_randnfun.jl](test/misc/test_randnfun.jl) | 23 / 0 | 23 / 0 / 0 | Count matched |
| `tests/misc/test_randnfun2.m` | [test/misc/test_randnfun2.jl](test/misc/test_randnfun2.jl) | 12 / 0 | 12 / 0 / 0 | Count matched |
| `tests/misc/test_randnfundisk.m` | [test/misc/test_randnfundisk.jl](test/misc/test_randnfundisk.jl) | 3 / 0 | 4 / 0 / 0 | Three statistical checks use MATLAB's draws. One extra check exercises the Julia RNG path. |
| `tests/misc/test_randnfunsphere.m` | [test/misc/test_randnfunsphere.jl](test/misc/test_randnfunsphere.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/misc/test_ratinterp.m` | [test/misc/test_ratinterp.jl](test/misc/test_ratinterp.jl) | 23 / 0 | 21 / 0 / 0 | Checks 1–23 are present. Cases 2–4, 5–7, and 9–11 run in three loops. Checks 2–11 split degree and full complex pole predicates. Check 20 uses a Domain. The repeated cases 21–22 are both present. |
| `tests/misc/test_smoothie.m` | [test/misc/test_smoothie.jl](test/misc/test_smoothie.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/misc/test_splitting.m` | [test/misc/test_splitting.jl](test/misc/test_splitting.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/misc/test_trigBary.m` | [test/misc/test_trigBary.jl](test/misc/test_trigBary.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/misc/test_ultra2ultra.m` | [test/misc/test_ultra2ultra.jl](test/misc/test_ultra2ultra.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/misc/test_ultrapoly.m` | [test/misc/test_ultrapoly.jl](test/misc/test_ultrapoly.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/misc/test_ultrapts.m` | [test/misc/test_ultrapts.jl](test/misc/test_ultrapts.jl) | 40 / 0 | 40 / 0 / 0 | Count matched |

### operatorBlock

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/operatorBlock/test_isNotMultOrDiff.m` | [test/operatorBlock/test_isNotMultOrDiff.jl](test/operatorBlock/test_isNotMultOrDiff.jl) | 12 / 0 | 12 / 0 / 0 | Count matched |

### singfun

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/singfun/test_chebcoeffs.m` | [test/singfun/test_chebcoeffs.jl](test/singfun/test_chebcoeffs.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/singfun/test_compose.m` | [test/singfun/test_compose.jl](test/singfun/test_compose.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/singfun/test_conj.m` | [test/singfun/test_conj.jl](test/singfun/test_conj.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/singfun/test_cumsum.m` | [test/singfun/test_cumsum.jl](test/singfun/test_cumsum.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/singfun/test_diff.m` | [test/singfun/test_diff.jl](test/singfun/test_diff.jl) | 9 / 0 | 9 / 0 / 0 | Count matched |
| `tests/singfun/test_feval.m` | [test/singfun/test_feval.jl](test/singfun/test_feval.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/singfun/test_flipud.m` | [test/singfun/test_flipud.jl](test/singfun/test_flipud.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/singfun/test_imag.m` | [test/singfun/test_imag.jl](test/singfun/test_imag.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/singfun/test_innerProduct.m` | [test/singfun/test_innerProduct.jl](test/singfun/test_innerProduct.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/singfun/test_isempty.m` | [test/singfun/test_isempty.jl](test/singfun/test_isempty.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/singfun/test_isequal.m` | [test/singfun/test_isequal.jl](test/singfun/test_isequal.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/singfun/test_isfinite.m` | [test/singfun/test_isfinite.jl](test/singfun/test_isfinite.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/singfun/test_isnan.m` | [test/singfun/test_isnan.jl](test/singfun/test_isnan.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/singfun/test_make.m` | [test/singfun/test_make.jl](test/singfun/test_make.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/singfun/test_minandmax.m` | [test/singfun/test_minandmax.jl](test/singfun/test_minandmax.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/singfun/test_plus.m` | [test/singfun/test_plus.jl](test/singfun/test_plus.jl) | 10 / 0 | 15 / 0 / 0 | Checks 1–15 are asserted individually. Each MATLAB range assignment at 4–5, 6–7, 8–9, 10–11, and 12–13 yields two separate Julia assertions. |
| `tests/singfun/test_rdivide.m` | [test/singfun/test_rdivide.jl](test/singfun/test_rdivide.jl) | 17 / 0 | 17 / 0 / 0 | Count matched |
| `tests/singfun/test_real.m` | [test/singfun/test_real.jl](test/singfun/test_real.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/singfun/test_restrict.m` | [test/singfun/test_restrict.jl](test/singfun/test_restrict.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/singfun/test_roots.m` | [test/singfun/test_roots.jl](test/singfun/test_roots.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/singfun/test_singfun_constructor.m` | [test/singfun/test_singfun_constructor.jl](test/singfun/test_singfun_constructor.jl) | 24 / 0 | 24 / 0 / 0 | Count matched |
| `tests/singfun/test_sum.m` | [test/singfun/test_sum.jl](test/singfun/test_sum.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/singfun/test_times.m` | [test/singfun/test_times.jl](test/singfun/test_times.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |
| `tests/singfun/test_zeroSingFun.m` | [test/singfun/test_zeroSingFun.jl](test/singfun/test_zeroSingFun.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |

### spherefun

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/spherefun/test_BMCsvd.m` | [test/spherefun/test_BMCsvd.jl](test/spherefun/test_BMCsvd.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/spherefun/test_HelmholtzSolver.m` | [test/spherefun/test_HelmholtzSolver.jl](test/spherefun/test_HelmholtzSolver.jl) | 1 / 1 | 1 / 0 / 0 | Count matched |
| `tests/spherefun/test_Poisson.m` | [test/spherefun/test_Poisson.jl](test/spherefun/test_Poisson.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/spherefun/test_abs.m` | [test/spherefun/test_abs.jl](test/spherefun/test_abs.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/spherefun/test_biharm.m` | [test/spherefun/test_biharm.jl](test/spherefun/test_biharm.jl) | 2 / 1 | 2 / 0 / 0 | Count matched |
| `tests/spherefun/test_cdr.m` | [test/spherefun/test_cdr.jl](test/spherefun/test_cdr.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/spherefun/test_coeffs2.m` | [test/spherefun/test_coeffs2.jl](test/spherefun/test_coeffs2.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/spherefun/test_coeffs2vals_vals2coeffs.m` | [test/spherefun/test_coeffs2vals_vals2coeffs.jl](test/spherefun/test_coeffs2vals_vals2coeffs.jl) | 5 / 1 | 5 / 0 / 0 | Count matched |
| `tests/spherefun/test_composition_operators.m` | [test/spherefun/test_composition_operators.jl](test/spherefun/test_composition_operators.jl) | 11 / 0 | 11 / 0 / 0 | Count matched |
| `tests/spherefun/test_constructor.m` | [test/spherefun/test_constructor.jl](test/spherefun/test_constructor.jl) | 33 / 0 | 30 / 0 / 0 | Count matched across 30 distinct indices |
| `tests/spherefun/test_curl.m` | [test/spherefun/test_curl.jl](test/spherefun/test_curl.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/spherefun/test_diff.m` | [test/spherefun/test_diff.jl](test/spherefun/test_diff.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |
| `tests/spherefun/test_emptyObjects.m` | [test/spherefun/test_emptyObjects.jl](test/spherefun/test_emptyObjects.jl) | 0 / 2 | 1 / 0 / 0 | One Julia assertion checks the outcome of the try/catch. MATLAB assigns success and failure separately. |
| `tests/spherefun/test_feval.m` | [test/spherefun/test_feval.jl](test/spherefun/test_feval.jl) | 10 / 0 | 9 / 0 / 0 | Count matched across 9 distinct indices |
| `tests/spherefun/test_fevalm.m` | [test/spherefun/test_fevalm.jl](test/spherefun/test_fevalm.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/spherefun/test_gaussfilt.m` | [test/spherefun/test_gaussfilt.jl](test/spherefun/test_gaussfilt.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/spherefun/test_get.m` | [test/spherefun/test_get.jl](test/spherefun/test_get.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/spherefun/test_grad.m` | [test/spherefun/test_grad.jl](test/spherefun/test_grad.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/spherefun/test_inherited.m` | [test/spherefun/test_inherited.jl](test/spherefun/test_inherited.jl) | 28 / 0 | 28 / 0 / 0 | Count matched |
| `tests/spherefun/test_isempty.m` | [test/spherefun/test_isempty.jl](test/spherefun/test_isempty.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/spherefun/test_iszero.m` | [test/spherefun/test_iszero.jl](test/spherefun/test_iszero.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/spherefun/test_laplacian.m` | [test/spherefun/test_laplacian.jl](test/spherefun/test_laplacian.jl) | 3 / 1 | 3 / 0 / 0 | Count matched |
| `tests/spherefun/test_minandmax2est.m` | [test/spherefun/test_minandmax2est.jl](test/spherefun/test_minandmax2est.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/spherefun/test_norm.m` | [test/spherefun/test_norm.jl](test/spherefun/test_norm.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/spherefun/test_optimization.m` | [test/spherefun/test_optimization.jl](test/spherefun/test_optimization.jl) | 3 / 1 | 4 / 0 / 0 | Count matched including the unindexed result |
| `tests/spherefun/test_partitionCombine.m` | [test/spherefun/test_partitionCombine.jl](test/spherefun/test_partitionCombine.jl) | 13 / 0 | 12 / 0 / 0 | Count matched across 12 distinct indices |
| `tests/spherefun/test_plus.m` | [test/spherefun/test_plus.jl](test/spherefun/test_plus.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/spherefun/test_power.m` | [test/spherefun/test_power.jl](test/spherefun/test_power.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/spherefun/test_projection.m` | [test/spherefun/test_projection.jl](test/spherefun/test_projection.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/spherefun/test_rank.m` | [test/spherefun/test_rank.jl](test/spherefun/test_rank.jl) | 8 / 0 | 4 / 0 / 0 | All four rank inequalities are asserted directly. MATLAB assigns success and failure separately for each inequality. |
| `tests/spherefun/test_roots.m` | [test/spherefun/test_roots.jl](test/spherefun/test_roots.jl) | 8 / 0 | 6 / 0 / 0 | Checks 1–2 each combine the two possible empty/nonempty outcomes. Checks 3–5 are individual. Julia repeats the final coordinate residual for each zero contour, as MATLAB does at `5+j`. |
| `tests/spherefun/test_rotate.m` | [test/spherefun/test_rotate.jl](test/spherefun/test_rotate.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/spherefun/test_sample.m` | [test/spherefun/test_sample.jl](test/spherefun/test_sample.jl) | 16 / 0 | 8 / 0 / 0 | The even/odd grid cases execute in a loop. |
| `tests/spherefun/test_sphharm.m` | [test/spherefun/test_sphharm.jl](test/spherefun/test_sphharm.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/spherefun/test_subsref.m` | [test/spherefun/test_subsref.jl](test/spherefun/test_subsref.jl) | 12 / 0 | 12 / 0 / 0 | Count matched |
| `tests/spherefun/test_sum2.m` | [test/spherefun/test_sum2.jl](test/spherefun/test_sum2.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/spherefun/test_svd.m` | [test/spherefun/test_svd.jl](test/spherefun/test_svd.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/spherefun/test_times.m` | [test/spherefun/test_times.jl](test/spherefun/test_times.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/spherefun/test_vertcat.m` | [test/spherefun/test_vertcat.jl](test/spherefun/test_vertcat.jl) | 3 / 0 | 2 / 0 / 0 | Count matched across 2 distinct indices |

### spherefunv

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/spherefunv/test_arithmetic.m` | [test/spherefunv/test_arithmetic.jl](test/spherefunv/test_arithmetic.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/spherefunv/test_coeffs_vals.m` | [test/spherefunv/test_coeffs_vals.jl](test/spherefunv/test_coeffs_vals.jl) | 13 / 1 | 13 / 0 / 0 | Count matched |
| `tests/spherefunv/test_compose.m` | [test/spherefunv/test_compose.jl](test/spherefunv/test_compose.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/spherefunv/test_conj_imag_real.m` | [test/spherefunv/test_conj_imag_real.jl](test/spherefunv/test_conj_imag_real.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/spherefunv/test_constructor.m` | [test/spherefunv/test_constructor.jl](test/spherefunv/test_constructor.jl) | 9 / 0 | 6 / 0 / 0 | Count matched across 6 distinct indices |
| `tests/spherefunv/test_cross.m` | [test/spherefunv/test_cross.jl](test/spherefunv/test_cross.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/spherefunv/test_curl.m` | [test/spherefunv/test_curl.jl](test/spherefunv/test_curl.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/spherefunv/test_div.m` | [test/spherefunv/test_div.jl](test/spherefunv/test_div.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/spherefunv/test_dot.m` | [test/spherefunv/test_dot.jl](test/spherefunv/test_dot.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/spherefunv/test_empty.m` | [test/spherefunv/test_empty.jl](test/spherefunv/test_empty.jl) | 0 / 2 | 1 / 0 / 0 | One Julia assertion checks the outcome of the try/catch. MATLAB assigns success and failure separately. |
| `tests/spherefunv/test_feval.m` | [test/spherefunv/test_feval.jl](test/spherefunv/test_feval.jl) | 6 / 0 | 5 / 0 / 0 | Count matched across 5 distinct indices |
| `tests/spherefunv/test_helmholtzdecomp.m` | [test/spherefunv/test_helmholtzdecomp.jl](test/spherefunv/test_helmholtzdecomp.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/spherefunv/test_minandmax2est.m` | [test/spherefunv/test_minandmax2est.jl](test/spherefunv/test_minandmax2est.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/spherefunv/test_size.m` | [test/spherefunv/test_size.jl](test/spherefunv/test_size.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/spherefunv/test_subsref.m` | [test/spherefunv/test_subsref.jl](test/spherefunv/test_subsref.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/spherefunv/test_syntax.m` | [test/spherefunv/test_syntax.jl](test/spherefunv/test_syntax.jl) | 2 / 1 | 2 / 0 / 0 | Count matched |
| `tests/spherefunv/test_tangentnormal.m` | [test/spherefunv/test_tangentnormal.jl](test/spherefunv/test_tangentnormal.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/spherefunv/test_times_divide.m` | [test/spherefunv/test_times_divide.jl](test/spherefunv/test_times_divide.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |
| `tests/spherefunv/test_transpose.m` | [test/spherefunv/test_transpose.jl](test/spherefunv/test_transpose.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/spherefunv/test_vectorRelations.m` | [test/spherefunv/test_vectorRelations.jl](test/spherefunv/test_vectorRelations.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/spherefunv/test_vertcat.m` | [test/spherefunv/test_vertcat.jl](test/spherefunv/test_vertcat.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/spherefunv/test_vort.m` | [test/spherefunv/test_vort.jl](test/spherefunv/test_vort.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |

### treeVar

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/treeVar/test_bivariate.m` | [test/treeVar/test_bivariate.jl](test/treeVar/test_bivariate.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |
| `tests/treeVar/test_diffArguments.m` | [test/treeVar/test_diffArguments.jl](test/treeVar/test_diffArguments.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/treeVar/test_printTree.m` | [test/treeVar/test_printTree.jl](test/treeVar/test_printTree.jl) | 4 / 2 | 6 / 0 / 0 | Checks 1–4 have four calls to the nonthrowing helper. The unindexed true/false assignments are its return values. Julia adds two printed-string checks. |
| `tests/treeVar/test_sortConditions.m` | [test/treeVar/test_sortConditions.jl](test/treeVar/test_sortConditions.jl) | 12 / 1 | 25 / 0 / 0 | Checks all 12 index permutations and the 13 error identifiers from `errorPass`, which MATLAB appends in its aggregate result. |
| `tests/treeVar/test_toFirstOrder.m` | [test/treeVar/test_toFirstOrder.jl](test/treeVar/test_toFirstOrder.jl) | 96 / 1 | 98 / 0 / 0 | Checks the five predicates for each of the 19 problems and both error identifiers. Julia also checks the problem 1 derivative order and the problem 5 residual that overwrites its MATLAB result slot. |
| `tests/treeVar/test_univariate.m` | [test/treeVar/test_univariate.jl](test/treeVar/test_univariate.jl) | 0 / 1 | 1 / 0 / 0 | Count matched including the unindexed result |

### trigspec

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/trigspec/test_multmat.m` | [test/trigspec/test_multmat.jl](test/trigspec/test_multmat.jl) | 4 / 0 | 1 / 0 / 0 | The four matrix-size cases run in a loop. |

### trigtech

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/trigtech/test_abs.m` | [test/trigtech/test_abs.jl](test/trigtech/test_abs.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/trigtech/test_alias.m` | [test/trigtech/test_alias.jl](test/trigtech/test_alias.jl) | 6 / 1 | 6 / 0 / 0 | Count matched |
| `tests/trigtech/test_any.m` | [test/trigtech/test_any.jl](test/trigtech/test_any.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/trigtech/test_assignColumns.m` | [test/trigtech/test_assignColumns.jl](test/trigtech/test_assignColumns.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/trigtech/test_cell2mat.m` | [test/trigtech/test_cell2mat.jl](test/trigtech/test_cell2mat.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/trigtech/test_circconv.m` | [test/trigtech/test_circconv.jl](test/trigtech/test_circconv.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/trigtech/test_coeffs2vals.m` | [test/trigtech/test_coeffs2vals.jl](test/trigtech/test_coeffs2vals.jl) | 15 / 0 | 15 / 0 / 0 | Count matched |
| `tests/trigtech/test_compose.m` | [test/trigtech/test_compose.jl](test/trigtech/test_compose.jl) | 13 / 0 | 11 / 0 / 0 | Count matched across 11 distinct indices |
| `tests/trigtech/test_conj.m` | [test/trigtech/test_conj.jl](test/trigtech/test_conj.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/trigtech/test_constructor.m` | [test/trigtech/test_constructor.jl](test/trigtech/test_constructor.jl) | 12 / 0 | 9 / 0 / 0 | Count matched across 9 distinct indices |
| `tests/trigtech/test_cumsum.m` | [test/trigtech/test_cumsum.jl](test/trigtech/test_cumsum.jl) | 11 / 0 | 9 / 0 / 0 | Count matched across 9 distinct indices |
| `tests/trigtech/test_diff.m` | [test/trigtech/test_diff.jl](test/trigtech/test_diff.jl) | 17 / 0 | 17 / 0 / 0 | Count matched |
| `tests/trigtech/test_diffmat.m` | [test/trigtech/test_diffmat.jl](test/trigtech/test_diffmat.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |
| `tests/trigtech/test_feval.m` | [test/trigtech/test_feval.jl](test/trigtech/test_feval.jl) | 14 / 0 | 14 / 0 / 0 | Count matched |
| `tests/trigtech/test_fliplr.m` | [test/trigtech/test_fliplr.jl](test/trigtech/test_fliplr.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/trigtech/test_flipud.m` | [test/trigtech/test_flipud.jl](test/trigtech/test_flipud.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/trigtech/test_happinessCheck.m` | [test/trigtech/test_happinessCheck.jl](test/trigtech/test_happinessCheck.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/trigtech/test_imag.m` | [test/trigtech/test_imag.jl](test/trigtech/test_imag.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/trigtech/test_innerProduct.m` | [test/trigtech/test_innerProduct.jl](test/trigtech/test_innerProduct.jl) | 12 / 0 | 11 / 0 / 0 | Count matched across 11 distinct indices |
| `tests/trigtech/test_isempty.m` | [test/trigtech/test_isempty.jl](test/trigtech/test_isempty.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/trigtech/test_isequal.m` | [test/trigtech/test_isequal.jl](test/trigtech/test_isequal.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/trigtech/test_isfinite.m` | [test/trigtech/test_isfinite.jl](test/trigtech/test_isfinite.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/trigtech/test_isinf.m` | [test/trigtech/test_isinf.jl](test/trigtech/test_isinf.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/trigtech/test_isnan.m` | [test/trigtech/test_isnan.jl](test/trigtech/test_isnan.jl) | 7 / 0 | 5 / 0 / 0 | Count matched across 5 distinct indices |
| `tests/trigtech/test_isreal.m` | [test/trigtech/test_isreal.jl](test/trigtech/test_isreal.jl) | 6 / 0 | 6 / 0 / 0 | Count matched |
| `tests/trigtech/test_iszero.m` | [test/trigtech/test_iszero.jl](test/trigtech/test_iszero.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/trigtech/test_length.m` | [test/trigtech/test_length.jl](test/trigtech/test_length.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/trigtech/test_mat2cell.m` | [test/trigtech/test_mat2cell.jl](test/trigtech/test_mat2cell.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/trigtech/test_max.m` | [test/trigtech/test_max.jl](test/trigtech/test_max.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/trigtech/test_min.m` | [test/trigtech/test_min.jl](test/trigtech/test_min.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/trigtech/test_minandmax.m` | [test/trigtech/test_minandmax.jl](test/trigtech/test_minandmax.jl) | 8 / 0 | 7 / 0 / 0 | Count matched across 7 distinct indices |
| `tests/trigtech/test_minus.m` | [test/trigtech/test_minus.jl](test/trigtech/test_minus.jl) | 17 / 0 | 14 / 0 / 0 | Checks 1–21 are present. Checks 2–15 are asserted in pairs via the helper results. Check 16 follows the modern MATLAB implicit-expansion branch. |
| `tests/trigtech/test_mldivide.m` | [test/trigtech/test_mldivide.jl](test/trigtech/test_mldivide.jl) | 7 / 0 | 6 / 0 / 0 | Count matched across 6 distinct indices |
| `tests/trigtech/test_mrdivide.m` | [test/trigtech/test_mrdivide.jl](test/trigtech/test_mrdivide.jl) | 12 / 0 | 9 / 0 / 0 | Count matched across 9 distinct indices |
| `tests/trigtech/test_mtimes.m` | [test/trigtech/test_mtimes.jl](test/trigtech/test_mtimes.jl) | 18 / 0 | 14 / 0 / 0 | Count matched across 14 distinct indices |
| `tests/trigtech/test_plus.m` | [test/trigtech/test_plus.jl](test/trigtech/test_plus.jl) | 18 / 0 | 15 / 0 / 0 | Checks 1–23 are present. Checks 2–17 are asserted in pairs via the helper results. Check 18 follows the modern MATLAB implicit-expansion branch. |
| `tests/trigtech/test_poly.m` | [test/trigtech/test_poly.jl](test/trigtech/test_poly.jl) | 5 / 0 | 5 / 0 / 0 | Count matched |
| `tests/trigtech/test_prolong.m` | [test/trigtech/test_prolong.jl](test/trigtech/test_prolong.jl) | 11 / 0 | 11 / 0 / 0 | Count matched |
| `tests/trigtech/test_qr.m` | [test/trigtech/test_qr.jl](test/trigtech/test_qr.jl) | 13 / 0 | 12 / 0 / 0 | Checks 1–16 are asserted in pairs. Checks 17–18 and 20 are individual. Check 19 tests rank-deficient orthogonality at the original tolerance, before MATLAB overwrites the result with 1. |
| `tests/trigtech/test_quadpts.m` | [test/trigtech/test_quadpts.jl](test/trigtech/test_quadpts.jl) | 8 / 0 | 8 / 0 / 0 | Count matched |
| `tests/trigtech/test_rdivide.m` | [test/trigtech/test_rdivide.jl](test/trigtech/test_rdivide.jl) | 15 / 0 | 13 / 0 / 0 | Count matched across 13 distinct indices |
| `tests/trigtech/test_real.m` | [test/trigtech/test_real.jl](test/trigtech/test_real.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/trigtech/test_restrict.m` | [test/trigtech/test_restrict.jl](test/trigtech/test_restrict.jl) | 14 / 0 | 10 / 0 / 0 | Checks 1–8 are present. Each try/catch at 3–5 has one assertion. Both cases assigned to 9 are checked, including the overwritten multi-interval error. |
| `tests/trigtech/test_roots.m` | [test/trigtech/test_roots.jl](test/trigtech/test_roots.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/trigtech/test_sample.m` | [test/trigtech/test_sample.jl](test/trigtech/test_sample.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/trigtech/test_scaleInvariance.m` | [test/trigtech/test_scaleInvariance.jl](test/trigtech/test_scaleInvariance.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/trigtech/test_sign.m` | [test/trigtech/test_sign.jl](test/trigtech/test_sign.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/trigtech/test_simplify.m` | [test/trigtech/test_simplify.jl](test/trigtech/test_simplify.jl) | 13 / 0 | 13 / 0 / 0 | Count matched |
| `tests/trigtech/test_size.m` | [test/trigtech/test_size.jl](test/trigtech/test_size.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/trigtech/test_sum.m` | [test/trigtech/test_sum.jl](test/trigtech/test_sum.jl) | 11 / 0 | 11 / 0 / 0 | Count matched |
| `tests/trigtech/test_times.m` | [test/trigtech/test_times.jl](test/trigtech/test_times.jl) | 20 / 0 | 19 / 0 / 0 | Checks 1–23 are present. Pairs 2–3, 4–5, 17–18, and 19–20 share assertions. Check 15 asserts the error identifier. |
| `tests/trigtech/test_trigcoeffs.m` | [test/trigtech/test_trigcoeffs.jl](test/trigtech/test_trigcoeffs.jl) | 15 / 0 | 15 / 0 / 0 | Count matched |
| `tests/trigtech/test_vals2coeffs.m` | [test/trigtech/test_vals2coeffs.jl](test/trigtech/test_vals2coeffs.jl) | 10 / 0 | 10 / 0 / 0 | Count matched |

### unbndfun

| MATLAB test | Julia test | MATLAB indexed / unindexed | Julia test / broken / other | Check coverage |
| --- | --- | ---: | ---: | --- |
| `tests/unbndfun/test_changeMap.m` | [test/unbndfun/test_changeMap.jl](test/unbndfun/test_changeMap.jl) | 4 / 0 | 4 / 0 / 0 | Count matched |
| `tests/unbndfun/test_compose.m` | [test/unbndfun/test_compose.jl](test/unbndfun/test_compose.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/unbndfun/test_constructor.m` | [test/unbndfun/test_constructor.jl](test/unbndfun/test_constructor.jl) | 17 / 0 | 16 / 0 / 0 | Count matched across 16 distinct indices |
| `tests/unbndfun/test_createMap.m` | [test/unbndfun/test_createMap.jl](test/unbndfun/test_createMap.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/unbndfun/test_cumsum.m` | [test/unbndfun/test_cumsum.jl](test/unbndfun/test_cumsum.jl) | 7 / 0 | 6 / 0 / 0 | All active checks are present. MATLAB sets check 2 unconditionally to true and comments out its numerical setup. |
| `tests/unbndfun/test_diff.m` | [test/unbndfun/test_diff.jl](test/unbndfun/test_diff.jl) | 14 / 0 | 14 / 0 / 0 | Count matched |
| `tests/unbndfun/test_innerProduct.m` | [test/unbndfun/test_innerProduct.jl](test/unbndfun/test_innerProduct.jl) | 3 / 0 | 3 / 0 / 0 | Count matched |
| `tests/unbndfun/test_mldivide.m` | [test/unbndfun/test_mldivide.jl](test/unbndfun/test_mldivide.jl) | 1 / 0 | 1 / 0 / 0 | Count matched |
| `tests/unbndfun/test_mrdivide.m` | [test/unbndfun/test_mrdivide.jl](test/unbndfun/test_mrdivide.jl) | 2 / 0 | 2 / 0 / 0 | Count matched |
| `tests/unbndfun/test_restrict.m` | [test/unbndfun/test_restrict.jl](test/unbndfun/test_restrict.jl) | 7 / 0 | 7 / 0 / 0 | Count matched |
| `tests/unbndfun/test_sum.m` | [test/unbndfun/test_sum.jl](test/unbndfun/test_sum.jl) | 19 / 0 | 19 / 0 / 0 | Count matched |

## Excluded

<details><summary>+cheb package (parallel port) (27 files)</summary>

- `+cheb/bernoulli.m`
- `+cheb/bspline.m`
- `+cheb/choreo.m`
- `+cheb/choreosphere.m`
- `+cheb/gallery.m`
- `+cheb/gallery2.m`
- `+cheb/gallery3.m`
- `+cheb/galleryball.m`
- `+cheb/gallerydisk.m`
- `+cheb/gallerysphere.m`
- `+cheb/gallerytrig.m`
- `+cheb/normal2.m`
- `+cheb/readme.m`
- `+cheb/revolution.m`
- `+cheb/x.m`
- `+cheb/xy.m`
- `+cheb/xydisk.m`
- `+cheb/xyz.m`
- `+cheb/xyzsphere.m`
- `tests/cheb/test_bernoulli.m`
- `tests/cheb/test_bspline.m`
- `tests/cheb/test_gallery.m`
- `tests/cheb/test_gallery2.m`
- `tests/cheb/test_galleryball.m`
- `tests/cheb/test_gallerytrig.m`
- `tests/cheb/test_normal2.m`
- `tests/cheb/test_revolution.m`

</details>

<details><summary>ChebGUI (75 files)</summary>

- `@chebgui/bcReform.m`
- `@chebgui/chebgui.m`
- `@chebgui/constructInit.m`
- `@chebgui/demo.m`
- `@chebgui/demo2chebgui.m`
- `@chebgui/display.m`
- `@chebgui/displayBVPinfo.m`
- `@chebgui/displayIVPinfo.m`
- `@chebgui/isIVPorFVP.m`
- `@chebgui/set.m`
- `@chebgui/setupFields.m`
- `@chebgui/setupODEoptions.m`
- `@chebgui/show.m`
- `@chebgui/solve.m`
- `@chebgui/solveGUI.m`
- `@chebgui/solveGUIbvp.m`
- `@chebgui/solveGUIeig.m`
- `@chebgui/solveGUIivp.m`
- `@chebgui/solveGUIpde.m`
- `@chebgui/subsasgn.m`
- `@chebguiController/callbackBCs.m`
- `@chebguiController/changeFontsize.m`
- `@chebguiController/chebguiController.m`
- `@chebguiController/clear.m`
- `@chebguiController/drawLogo.m`
- `@chebguiController/initalizeFields.m`
- `@chebguiController/loadDemoMenu.m`
- `@chebguiController/plotEigenmodes.m`
- `@chebguiController/populate.m`
- `@chebguiController/removeTabs.m`
- `@chebguiController/setupPanelDiscretization.m`
- `@chebguiController/setupPanelFigures.m`
- `@chebguiController/setupPanelIVPsolver.m`
- `@chebguiController/setupPanelInput.m`
- `@chebguiController/setupPanelType.m`
- `@chebguiController/setupPanels.m`
- `@chebguiController/switchMode.m`
- `@chebguiExporter/chebguiExporter.m`
- `@chebguiExporterBVP/chebguiExporterBVP.m`
- `@chebguiExporterBVP/exportInfo.m`
- `@chebguiExporterBVP/printDescription.m`
- `@chebguiExporterBVP/printOptions.m`
- `@chebguiExporterBVP/printPostSolver.m`
- `@chebguiExporterBVP/printSetup.m`
- `@chebguiExporterBVP/printSolver.m`
- `@chebguiExporterEIG/chebguiExporterEIG.m`
- `@chebguiExporterEIG/exportInfo.m`
- `@chebguiExporterEIG/printDescription.m`
- `@chebguiExporterEIG/printOptions.m`
- `@chebguiExporterEIG/printPostSolver.m`
- `@chebguiExporterEIG/printSetup.m`
- `@chebguiExporterEIG/printSolver.m`
- `@chebguiExporterIVP/chebguiExporterIVP.m`
- `@chebguiExporterIVP/exportInfo.m`
- `@chebguiExporterIVP/printDescription.m`
- `@chebguiExporterIVP/printOptions.m`
- `@chebguiExporterIVP/printPostSolver.m`
- `@chebguiExporterIVP/printSetup.m`
- `@chebguiExporterIVP/printSolver.m`
- `@chebguiExporterPDE/chebguiExporterPDE.m`
- `@chebguiExporterPDE/exportInfo.m`
- `@chebguiExporterPDE/printDescription.m`
- `@chebguiExporterPDE/printOptions.m`
- `@chebguiExporterPDE/printPostSolver.m`
- `@chebguiExporterPDE/printSetup.m`
- `@chebguiExporterPDE/printSolver.m`
- `chebguiEdit.m`
- `chebguiWindow.m`
- `tests/chebgui/test_multipleOutputs.m`
- `tests/chebgui/test_parSimp.m`
- `tests/chebgui/test_stringParser.m`
- `tests/chebgui/test_toFileBVP.m`
- `tests/chebgui/test_toFileEIG.m`
- `tests/chebgui/test_toFileIVP.m`
- `tests/chebgui/test_toFilePDE.m`

</details>

<details><summary>Chebsnake (2 files)</summary>

- `chebsnake.m`
- `chebsnake2.m`

</details>

<details><summary>Plotting and graphics (169 files)</summary>

- `@ballfun/plot.m`
- `@ballfun/plotcoeffs.m`
- `@ballfun/scan.m`
- `@ballfun/slice.m`
- `@ballfun/surf.m`
- `@ballfunv/quiver.m`
- `@ballfunv/quiver3.m`
- `@bndfun/plotData.m`
- `@chebfun/arrowplot.m`
- `@chebfun/chebellipseplot.m`
- `@chebfun/comet.m`
- `@chebfun/comet3.m`
- `@chebfun/cylinder.m`
- `@chebfun/fill.m`
- `@chebfun/loglog.m`
- `@chebfun/mesh.m`
- `@chebfun/movie.m`
- `@chebfun/parsePlotStyle.m`
- `@chebfun/plot.m`
- `@chebfun/plot3.m`
- `@chebfun/plotData.m`
- `@chebfun/plotcoeffs.m`
- `@chebfun/plotregion.m`
- `@chebfun/semilogx.m`
- `@chebfun/semilogy.m`
- `@chebfun/sound.m`
- `@chebfun/spy.m`
- `@chebfun/surf.m`
- `@chebfun/surface.m`
- `@chebfun/surfc.m`
- `@chebfun/waterfall.m`
- `@chebfun2/chebpolyplot.m`
- `@chebfun2/chebpolyplot2.m`
- `@chebfun2/contour.m`
- `@chebfun2/contour3.m`
- `@chebfun2/contourf.m`
- `@chebfun2/explain.m`
- `@chebfun2/mesh.m`
- `@chebfun2/pivotplot.m`
- `@chebfun2/plot.m`
- `@chebfun2/plotcoeffs.m`
- `@chebfun2/plotcoeffs2.m`
- `@chebfun2/quiver.m`
- `@chebfun2/quiver3.m`
- `@chebfun2/surf.m`
- `@chebfun2/surface.m`
- `@chebfun2/waterfall.m`
- `@chebfun2v/quiver.m`
- `@chebfun2v/quiver3.m`
- `@chebfun2v/surf.m`
- `@chebfun3/coreplot.m`
- `@chebfun3/isosurface.m`
- `@chebfun3/plot.m`
- `@chebfun3/plotcoeffs.m`
- `@chebfun3/private/openFigInCurrentFigure.m`
- `@chebfun3/scan.m`
- `@chebfun3/slice.m`
- `@chebfun3/surf.m`
- `@chebfun3t/plotcoeffs.m`
- `@chebfun3v/quiver3.m`
- `@chebmatrix/plot.m`
- `@chebmatrix/plotcoeffs.m`
- `@chebmatrix/spy.m`
- `@chebmatrix/waterfall.m`
- `@chebop/quiver.m`
- `@chebop/spy.m`
- `@chebtech/plot.m`
- `@chebtech/plot3.m`
- `@chebtech/plotData.m`
- `@chebtech/plotcoeffs.m`
- `@chebtech/plotregionData.m`
- `@classicfun/plot.m`
- `@classicfun/plot3.m`
- `@classicfun/plotcoeffs.m`
- `@classicfun/plotregionData.m`
- `@deltafun/plot.m`
- `@deltafun/plotData.m`
- `@deltafun/plotcoeffs.m`
- `@diskfun/contour.m`
- `@diskfun/contour3.m`
- `@diskfun/contourf.m`
- `@diskfun/mesh.m`
- `@diskfun/pivotplot.m`
- `@diskfun/plot.m`
- `@diskfun/plotcoeffs.m`
- `@diskfun/plotcoeffs2.m`
- `@diskfun/quiver.m`
- `@diskfun/quiver3.m`
- `@diskfun/surf.m`
- `@diskfun/surface.m`
- `@diskfun/waterfall.m`
- `@diskfunv/quiver.m`
- `@linop/spy.m`
- `@opDiscretization/spy.m`
- `@separableApprox/contour.m`
- `@separableApprox/contour3.m`
- `@separableApprox/contourf.m`
- `@separableApprox/mesh.m`
- `@separableApprox/pivotplot.m`
- `@separableApprox/plot.m`
- `@separableApprox/plotcoeffs.m`
- `@separableApprox/plotcoeffs2.m`
- `@separableApprox/quiver.m`
- `@separableApprox/quiver3.m`
- `@separableApprox/surf.m`
- `@separableApprox/surface.m`
- `@separableApprox/waterfall.m`
- `@singfun/plot.m`
- `@singfun/plot3.m`
- `@singfun/plotData.m`
- `@singfun/plotcoeffs.m`
- `@singfun/plotregionData.m`
- `@spherefun/contour.m`
- `@spherefun/contour3.m`
- `@spherefun/contourf.m`
- `@spherefun/mesh.m`
- `@spherefun/pivotplot.m`
- `@spherefun/plot.m`
- `@spherefun/plotEarth.m`
- `@spherefun/plotcoeffs.m`
- `@spherefun/plotcoeffs2.m`
- `@spherefun/quiver.m`
- `@spherefun/quiver3.m`
- `@spherefun/surf.m`
- `@spherefun/surface.m`
- `@spherefun/waterfall.m`
- `@spherefunv/quiver.m`
- `@spherefunv/quiver3.m`
- `@treeVar/plotTree.m`
- `@trigtech/plot.m`
- `@trigtech/plot3.m`
- `@trigtech/plotData.m`
- `@trigtech/plotcoeffs.m`
- `@trigtech/plotregionData.m`
- `@unbndfun/plotData.m`
- `ATAPformats.m`
- `ODEformats.m`
- `cheb2logo.m`
- `cheblogo.m`
- `chebpolyplot.m`
- `explain.m`
- `phaseplot.m`
- `scribble.m`
- `scribble2.m`
- `tests/chebfun/test_comet.m`
- `tests/chebfun/test_comet3.m`
- `tests/chebfun/test_plot.m`
- `tests/chebfun/test_plot_xylim.m`
- `tests/chebfun/test_plotcoeffs.m`
- `tests/chebfun/test_waterfall.m`
- `tests/chebfun2/test_contour.m`
- `tests/chebfun2/test_contour3.m`
- `tests/chebfun2/test_plotting.m`
- `tests/chebfun2/test_surf.m`
- `tests/chebfun2v/test_plotting.m`
- `tests/chebfun3/test_plotting.m`
- `tests/chebfun3v/test_quiver3.m`
- `tests/chebmatrix/test_plot.m`
- `tests/chebmatrix/test_plotcoeffs.m`
- `tests/chebmatrix/test_waterfall.m`
- `tests/chebop/test_quiver.m`
- `tests/diskfun/test_contour3.m`
- `tests/diskfun/test_plotting.m`
- `tests/diskfunv/test_plotting.m`
- `tests/misc/test_scribble.m`
- `tests/spherefun/test_contour3.m`
- `tests/spherefun/test_plotting.m`
- `tests/spherefunv/test_plotting.m`
- `tests/treeVar/test_plotTree.m`

</details>

<details><summary>Spin family (parallel port) (99 files)</summary>

- `@expinteg/computeCoeffs.m`
- `@expinteg/expinteg.m`
- `@expinteg/gammaEval.m`
- `@expinteg/gammaFun.m`
- `@expinteg/oneStep.m`
- `@expinteg/phiEval.m`
- `@expinteg/phiFun.m`
- `@expinteg/psiEval.m`
- `@expinteg/startMultistep.m`
- `@imex/computeCoeffs.m`
- `@imex/imex.m`
- `@imex/oneStep.m`
- `@imex/startMultistep.m`
- `@spinop/discretize.m`
- `@spinop/getChebfunType.m`
- `@spinop/getCoeffs2ValsTransform.m`
- `@spinop/getDealiasingIndexes.m`
- `@spinop/getDimension.m`
- `@spinop/getGrid.m`
- `@spinop/getPreference.m`
- `@spinop/getVals2CoeffsTransform.m`
- `@spinop/initializeMovie.m`
- `@spinop/isDiag.m`
- `@spinop/reshapeData.m`
- `@spinop/reshapeGrid.m`
- `@spinop/spinop.m`
- `@spinop/updateMovie.m`
- `@spinop2/discretize.m`
- `@spinop2/getChebfunType.m`
- `@spinop2/getCoeffs2ValsTransform.m`
- `@spinop2/getDealiasingIndexes.m`
- `@spinop2/getDimension.m`
- `@spinop2/getGrid.m`
- `@spinop2/getPreference.m`
- `@spinop2/getVals2CoeffsTransform.m`
- `@spinop2/initializeMovie.m`
- `@spinop2/isDiag.m`
- `@spinop2/reshapeData.m`
- `@spinop2/reshapeGrid.m`
- `@spinop2/spinop2.m`
- `@spinop2/updateMovie.m`
- `@spinop3/discretize.m`
- `@spinop3/getChebfunType.m`
- `@spinop3/getCoeffs2ValsTransform.m`
- `@spinop3/getDealiasingIndexes.m`
- `@spinop3/getDimension.m`
- `@spinop3/getGrid.m`
- `@spinop3/getPreference.m`
- `@spinop3/getVals2CoeffsTransform.m`
- `@spinop3/initializeMovie.m`
- `@spinop3/isDiag.m`
- `@spinop3/reshapeData.m`
- `@spinop3/reshapeGrid.m`
- `@spinop3/spinop3.m`
- `@spinop3/updateMovie.m`
- `@spinoperator/computeLR.m`
- `@spinoperator/feval.m`
- `@spinoperator/solvepde.m`
- `@spinoperator/spinoperator.m`
- `@spinoperator/subsref.m`
- `@spinopsphere/discretize.m`
- `@spinopsphere/getChebfunType.m`
- `@spinopsphere/getCoeffs2ValsTransform.m`
- `@spinopsphere/getDealiasingIndexes.m`
- `@spinopsphere/getDimension.m`
- `@spinopsphere/getGrid.m`
- `@spinopsphere/getPreference.m`
- `@spinopsphere/getVals2CoeffsTransform.m`
- `@spinopsphere/initializeMovie.m`
- `@spinopsphere/isDiag.m`
- `@spinopsphere/reshapeData.m`
- `@spinopsphere/reshapeGrid.m`
- `@spinopsphere/spinopsphere.m`
- `@spinopsphere/updateMovie.m`
- `@spinpref/spinpref.m`
- `@spinpref2/spinpref2.m`
- `@spinpref3/spinpref3.m`
- `@spinpreference/spinpreference.m`
- `@spinprefsphere/spinprefsphere.m`
- `@spinscheme/spinscheme.m`
- `spin.m`
- `spin2.m`
- `spin3.m`
- `spincomp.m`
- `spinsphere.m`
- `tests/spinop/test_spin.m`
- `tests/spinop/test_spinop.m`
- `tests/spinop2/test_spin2.m`
- `tests/spinop2/test_spinop2.m`
- `tests/spinop3/test_spin3.m`
- `tests/spinop3/test_spinop3.m`
- `tests/spinopsphere/test_spinopsphere.m`
- `tests/spinopsphere/test_spinsphere.m`
- `tests/spinpref/test_spinpref.m`
- `tests/spinpref2/test_spinpref2.m`
- `tests/spinpref3/test_spinpref3.m`
- `tests/spinprefsphere/test_spinprefsphere.m`
- `tests/spinscheme/test_phiFun.m`
- `tests/spinscheme/test_startMultistep.m`

</details>
