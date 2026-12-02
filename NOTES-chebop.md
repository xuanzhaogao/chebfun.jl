# NOTES: chebop group (@chebop + @chebfun ODE/PDE methods)

Branch `worktree-agent-aa9d5114837c72428`.  Merged `main` (with linop and
the ad group) at 38ef92f.

## What is ported

### @chebop (src/chebop/types_chebop.jl, src/chebop/chebop/*.jl)

All 57 MATLAB files have a Julia counterpart:

| MATLAB | Julia | file |
|---|---|---|
| chebop.m (constructor, set.domain/op/lbc/rbc/bc/init, isempty, hasbc, getFunArgs) | `chebop(...)`, `setproperty!` (runs the MATLAB set methods), `isempty`, `hasbc`, `_chebop_getFunArgs` | chebop.jl |
| parseBC, numVars, nargin, getBCType, determineDiscretization, clearPeriodicBCs, vectorizeOp | `parseBC`, `numVars`, `nargin(N)`, `getBCType`, `determineDiscretization`, `clearPeriodicBCs`, `chebop_vectorizeOp` | parseBC.jl |
| feval, subsref `N(u)` | `feval(N, ...)`, `(N::ChebOp)(args...)` | feval.jl |
| linearize, linop, islinear | `linearize(N, u, x, linCheckFlag, paramReshapeFlag; nargout)`, `linop(N; nargout)`, `islinear` | linearize.jl |
| mtimes, plus, minus, times, rdivide, mrdivide, uminus, uplus, and, eye, ctranspose, adjoint | same names + `*`, `+`, `-`, `/`, `&`, `'` | arith.jl |
| mldivide, solvebvp, solvebvpLinear, solvebvpNonlinear, dampingErrorBased | `N \ f`, `mldivide(N, f, pref; nargout)`, `solvebvp(N, f, pref; nargout)`, ... | solvebvp.jl |
| displayInfo*, displayIVPinfo | `chebop_displayInfo(mode, ...)`, `chebop_displayInfoInit/Iter/Final/Linear/ExactInitial`, `chebop_displayIVPinfo` | displayInfo.jl |
| solveivp | `solveivp(N, rhs, pref; nargout)` (treeVar_toFirstOrder + chebfun_ode113/45/15s) | solveivp.jl |
| eigs, eig, expm, matrix, null, svds, polyeigs, wronskian | same names | eigs.jl |
| deflate, followpath, newtonBVP, tangentBVP | same names | followpath.jl |
| gmres, pcg, minres | same names (`nargout` up to 5) | krylov.jl |
| disp, display, spy, quiver | `show`/`disp`; `spy` errors (plotting); `quiver` returns the arrow data `(x, y, u, v)` | display.jl |

### @chebfun ODE/PDE methods (src/chebfun/ode/*.jl, src/chebfun/include_ode.jl)

| MATLAB | Julia |
|---|---|
| chebfun.ode113 / ode15s / ode45 | `chebfun_ode113`, `chebfun_ode15s`, `chebfun_ode45` (`t, y = ...; nargout = 2`) |
| chebfun.ode78 / ode89 | `chebfun_ode78`, `chebfun_ode89`: throw `ChebfunError` ("not available": the odesolvers component has no ode78/ode89) |
| constructODEsol, odesol (private static) | `chebfun_constructODEsol`, `chebfun_odesol` |
| bvp4c, bvp5c | `bvp4c(odefun, bcfun, y0::ChebFun, [param], [opts]; nargout)` (and bvp5c) |
| pde15s, pde23t, pdeSolve | `pde15s`, `pde23t`, `pdeSolve` (method of lines with CHEBDOUBLE / TRIGDOUBLE, ode15s / ode23t with a singular mass matrix) |
| pdeset (top level) | `pdeset` |
| quantumstates | `quantumstates(V, [n], [h], ["noplot"]; nargout)` (no plot) |
| deflationFun | `deflationFun(Nu::ChebFun, u, r::ChebFun, ...)` -> CHEBMATRIX version |

### Other

* `tools/compare/cases_chebop.jl`: 15 MATLAB-vs-Julia cases (linear and
  nonlinear BVPs, systems, parameters, damping, eigs, IVPs, chebfun ODE
  solvers, pde15s).  Result: 14/15 agree to <= 8e-13 (including solution
  lengths and Newton iteration counts); pde15s agrees to 1e-6 relative (= the
  PDE tolerance; the ode15s of the odesolvers component is a clean-room
  implementation, so step sequences differ from MATLAB's).

## Conventions / deviations from MATLAB

* **Function handles.** Operators and BCs are Julia closures:
  `(x, u) -> diff(u, 2) + x .* u`, `u -> ...`, `(x, u, v) -> [..; ..]`;
  MATLAB `u{k}` (CHEBMATRIX syntax) is `u[k]`.  `nargin` of a handle is
  computed from the method table (`_chebop_nargin`; varargs give MATLAB's
  negative counts).  Where MATLAB builds new handles with `eval` (mtimes,
  plus, uminus, eye, the adjoint op, solvebvp's `@(x,u) N.op(u)`), closures
  with the same number of arguments are built (`_chebop_withnargs`).
* **No automatic vectorization.** MATLAB's CHEBOP.VECTORIZEOP rewrites the
  string of an anonymous function (`*` -> `.*`, ...).  Julia closures cannot
  be rewritten: `chebop_vectorizeOp` is the identity, and operators must use
  dotted operations between functions (`u .* v`, `u .^ 2`).  The tests that
  relied on vectorization were ported with dotted operators; the `func2str`
  string comparisons in test_vectorizeOp are skipped.
* **numVars** for `(x, u) -> [u[1] ...; u[3]]` finds the largest constant
  index `k` in `u[k]` in the lowered code of the closure (MATLAB: regexp on
  `func2str`).
* **opShow / display.** Closures have no source text; `show(N)` prints the
  argument names, the domain and the BCs.  Plotting of Newton iterates
  (`pref.plotting`), `spy`, the plots of `quantumstates`/`followpath` and the
  PDE plots are not done (plotting component).
* **nargout.** `mldivide`, `solvebvp`, `solveivp`, `linearize`, `linop`,
  `eigs`, `svds`, `followpath`, `gmres`/`pcg`/`minres`, `chebfun_odeXXX`,
  `bvp4c/5c`, `pde15s`, `quantumstates` take `nargout` as in DESIGN 6:
  `u, v, info = mldivide(N, rhs; nargout = 3)`.  `N \ f` returns a CHEBFUN
  (scalar problems) or a CHEBMATRIX (systems, use `deal`).
* **N.lbc(u) etc.** MATLAB's chebop/subsref routes `N.lbc(u)` through
  `feval`; in Julia `N.lbc` is the stored closure and is called directly.
* `pdeSolve`: piecewise initial conditions are merged with `merge(u0, "all")`
  (MATLAB calls `merge(u0, 'all', 1025, tol)`, which errors in current
  MATLAB since merge takes at most 3 inputs).  The deprecated "diff as an
  input argument" syntax is detected from the closure's argument names.
* `chebop/minres`: MATLAB uses the undefined variable `n2b` in two error
  branches; `n2f` is used.
* `chebop/polyeigs`: MATLAB's `cellfun(@(v) isa(v, 'chebop'))` misses its
  cell argument (always errors); the evident intent is ported.

## Needed from other components

### linop (all verified with a local patch; the patches are NOT committed)

1. **valsDiscretization/outer** (src/linop/valsdiscretization.jl): `feval`
   of the row CHEBFUN `g` already returns a 1 x n row and MATLAB's weights
   `w` are a row: use
   `w = repeat(reshape(w, 1, :), size(fx, 2), 1); return fx * (w .* reshape(gx, 1, :))`
   (currently `permutedims(gx)` with a column `w` gives a DimensionMismatch).
   Needed by every deflated Newton solve (operatorBlock_outer in the
   ADCHEBFUN jacobian of deflationFun).
2. **chebmatrix/deflationFun** must also accept a CHEBFUN residual `Nu`:
   MATLAB dispatches `deflationFun(chebfun, chebfun, chebmatrix, ...)` to
   @chebmatrix (CHEBMATRIX is superior to CHEBFUN), e.g.
   `deflationFun(Nu::Union{ChebFun,AbstractChebMatrix}, u, r::AbstractChebMatrix, p, alp, type = "L2")`.
   (Do not type it so that it also captures `Nu::ADChebfun`: that is
   ambiguous with the ad group's `deflationFun(::ADChebfun, ::ADChebfun, ...)`.)
   With 1. and 2., test_deflate_{bratu,herceg,painleve} pass (6 checks,
   currently broken).
3. **chebcolloc compose** (`compose(disc::ChebColloc, y)`):
   `chebfun_whichInterval` returns Float64s; `intnum` must be converted to
   `Int` before `offset[i]` / `n[i]` (MATLAB doubles are valid indices).  With
   `intnum = Int.(min.(intnum, length(n)))` all 4 checks of
   test_pantograph pass (currently broken).
4. **times(::ChebFun, ::ChebMatrix)** (MATLAB chebmatrix/times: a non-scalar
   CHEBFUN is converted with `chebmatrix(b)` and multiplied blockwise):
   needed for `A * ev` with a 1 x k CHEBMATRIX of eigenfunctions
   (test_feval2 pass(3), broken).
5. **ultraS for systems and breakpoints differs from MATLAB.** Scalar
   problems without breakpoints agree with MATLAB to rounding, but
   (compare with `tools/compare`-style checks):
   * `L = chebop((x,u) -> diff(u,2) + a.*diff(u) + b.*u, [-pi 0 pi])`,
     `a = 0.3*sin(x).*exp(x/3)`, `b = 0.5*cos(2x)`, `lbc = 1`, `rbc = 2`:
     Julia length 49, u(1) = 1.5647192311040055; MATLAB 54,
     1.5647192383036583 (7e-9 difference);
   * the 2x2 system `[u - diff(v,2) + a.*u; diff(u) + b.*v]`, lbc `u - 1`,
     rbc `[v - 1/2; diff(v)]` on [-pi, pi]: same lengths (43/43) but u(1)
     0.010093241377744089 vs MATLAB 0.010093241385923379 (1e-9 relative);
     on [-pi, 0, pi]: lengths 52/52 vs 53/52.
   (chebcolloc1/2 agree with MATLAB on all of these.)  Consequences: the
   ultraS Newton iterations of test_nonlinSys1Breaks_US (diverges at
   iteration 3, while iterations 1-2 agree with MATLAB to all printed
   digits), test_nonlinSysDamping_US and test_scalarODE_breakpoints (ultraS
   part) fail; these 6 checks are marked broken (the nonlinSys1Breaks_US
   solve is not run, `ULTRAS_FIXED = false`, because the diverging
   iteration takes ~8 minutes).
6. `linopAdjoint` returns `op(x, v...)` (varargs); MATLAB builds
   `@(x, v1, ..., vm)` with one argument per row of L.  CHEBOP/ADJOINT wraps
   it with that arity (`_chebop_withnargs`), so nothing is needed, but
   `nargin` of the raw linop op is negative.
7. `chebmatrix' * chebmatrix` returns a 1x1 Matrix (MATLAB: a scalar);
   tests use `only(...)` (test_adjoint, test_null).

### ad group

Nothing missing: ADChebfun (arrays are `Vector{ADChebfun}`; fields
`func`, `jacobian`, `linearity`, `jumpLocations` are used directly),
`seed`, `adchebfun`, `deflationFun(::ADChebfun, ...)`,
`treeVar_toFirstOrder`, `treeVar_sortConditions`, `stringParser_str2anon`
+ `stringParser_anon2fun` are all used as provided.

### odesolvers

* `ode78` / `ode89` are not available, so `chebfun_ode78/89` throw
  (test_ivp has 4 checks marked broken: "needs odesolvers: ode78/ode89").
* pde15s results agree with MATLAB only to the PDE tolerance (1e-6): the
  ode15s of the odesolvers component is a clean-room implementation.

### Notes for the integrator

* @cheboppref lives in src/linop (not redefined here).
* The struct group's deprecated @domain operator methods and the calculus
  group's `kron` call `linop`, `operatorBlock_{cumsum,diff,eye,fred,mult,
  outer,volt,zeros}`, `functionalBlock_{feval,sum}`: all these names and
  argument orders exist in linop (checked).  The @domain ODE methods call
  `chebfun_ode113/ode15s/ode45`, which exist with those names.
* `chebfun.ode113` etc. are `chebfun_ode113`, ... (cheboppref's default
  `ivpSolver` resolves to `chebfun_ode113`).
* New exports (src/chebop/include_chebop.jl, src/chebfun/include_ode.jl):
  `ChebOp, chebop, linearize, solvebvp, solvebvpLinear, solveivp, numVars,
  nargin, islinear, hasbc, getBCType, determineDiscretization, parseBC,
  chebop_vectorizeOp, chebop_displayInfo, chebop_displayIVPinfo, ctranspose,
  mldivide, eigs, eig, expm, matrix, null, svds, polyeigs, wronskian,
  deflate, followpath, gmres, pcg, minres, quiver, disp`, and
  `chebfun_ode113, chebfun_ode15s, chebfun_ode45, chebfun_ode78,
  chebfun_ode89, chebfun_odesol, chebfun_constructODEsol, pdeset, pde15s,
  pde23t, pdeSolve, quantumstates, deflationFun`.
* `Test.detect_ambiguities`: no ambiguity involves this group (the `rhs`
  of `mldivide(::ChebOp, rhs)` is restricted to numbers, arrays, CHEBFUNs and
  CHEBMATRIX objects).

## Test results

Final run (after merging main 38ef92f, without any local linop patch): 104
test files, **594 passed, 21 broken, 0 failed, 0 errors**.

* test/chebop/: all 99 MATLAB files ported (test/chebop/runtests.jl added).
  Everything passes except the broken checks listed below.
* test/chebfun/test_ivp.jl: 8 pass, 4 broken (ode78/ode89 not available;
  `chebfun_ode78/89` are checked to throw).  test_bvp4c, test_bvp5c: 3/3.
* test/misc/test_pde15s.jl: 1/1 (only pass(1) is run by MATLAB's suite; the
  plotting demos in doTests() are not ported).  test_quantumstates.jl: 4/4.

Broken checks (all "needs linop", see above): deflate_bratu (2),
deflate_herceg (2), deflate_painleve (2), feval2 (1), pantograph (4),
nonlinSys1Breaks_US (3), nonlinSysDamping_US (2), scalarODE_breakpoints (1).
The deflation and pantograph tests are written so that they run the MATLAB
checks automatically once the linop fixes are in (the solve is attempted;
only if it throws are the checks marked broken); feval2 will report an
"unexpected pass" to flip; nonlinSys1Breaks_US needs `ULTRAS_FIXED = true`.

Adaptations in the tests (no tolerance was changed): dotted operators where
MATLAB relies on automatic vectorization; `func2str` comparisons of
test_vectorizeOp skipped; `only(...)` for 1x1 CHEBMATRIX products; MATLAB
`V(:, k)` of a CHEBMATRIX is the call syntax `V(:, k)`; MATLAB's own test
quirks kept (test_null checks err(k,8)/err(k,9) twice, test_intops pass(5)
passes iff the value is nonzero, test_maxnorm pass(4:5) are bypassed in
MATLAB).

Parity with MATLAB (tools/compare/cases_chebop.jl, tol 1e-10): solution
lengths, Newton iteration counts (with and without damping) and values agree
(relative differences <= 8e-13) for linear/nonlinear BVPs, systems,
parameter problems, eigenvalues, IVPs (ode113 via treeVar) and the CHEBFUN
ODE solvers; e.g. the Bratu problem gives bitwise the same Newton updates
(8.289990773779199e-02, 3.64e-04, 6.70e-09, 9.73e-18).  pde15s: 1e-6.
