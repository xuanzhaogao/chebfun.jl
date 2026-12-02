# NOTES: chebop group (@chebop + @chebfun ODE/PDE methods)

Worktree `worktree-agent-aa9d5114837c72428` after the merge of `main` at
96e83bf. The MATLAB inventory contains 57 `@chebop` files and 99
`tests/chebop/test_*.m` files. The Julia test basenames match all 99.

## What is ported

### @chebop (src/chebop/types_chebop.jl, src/chebop/chebop/*.jl)

All 57 MATLAB files have a Julia counterpart:

| MATLAB | Julia | file |
|---|---|---|
| chebop.m (constructor, set.domain/op/lbc/rbc/bc/init, isempty, hasbc, getFunArgs) | `chebop(...)`, `setproperty!` (runs the MATLAB set methods), `isempty`, `hasbc`, `_chebop_getFunArgs` | chebop.jl |
| parseBC, numVars, nargin, getBCType, determineDiscretization, clearPeriodicBCs | `parseBC`, `numVars`, `nargin(N)`, `getBCType`, `determineDiscretization`, `clearPeriodicBCs` | parseBC.jl |
| vectorizeOp | `chebop_vectorizeOp` | vectorizeOp.jl |
| feval, subsref `N(u)` | `feval(N, ...)`, `(N::ChebOp)(args...)` | feval.jl |
| linearize, linop, islinear | `linearize(N, u, x, linCheckFlag, paramReshapeFlag; nargout)`, `linop(N; nargout)`, `islinear` | linearize.jl |
| mtimes, plus, minus, times, rdivide, mrdivide, uminus, uplus, and, eye, ctranspose, adjoint | same names + `*`, `+`, `-`, `/`, `&`, `'` | arith.jl |
| mldivide, solvebvp, solvebvpLinear, solvebvpNonlinear, dampingErrorBased | `N \ f`, `mldivide(N, f, pref; nargout)`, `solvebvp(N, f, pref; nargout)`, ... | solvebvp.jl |
| displayInfo, displayInfoInit, displayInfoIter, displayInfoFinal, displayInfoLinear, displayInfoExactInitial, displayIVPinfo | `chebop_displayInfo(mode, ...)`, `chebop_displayInfoInit/Iter/Final/Linear/ExactInitial`, `chebop_displayIVPinfo` | displayInfo.jl |
| solveivp | `solveivp(N, rhs, pref; nargout)` (treeVar_toFirstOrder + chebfun_ode113/45/15s) | solveivp.jl |
| eigs, eig, expm, matrix, null, svds, polyeigs, wronskian | same names | eigs.jl |
| deflate, followpath, newtonBVP, tangentBVP | same names | followpath.jl |
| gmres, pcg, minres | same names (`nargout` up to 5) | krylov.jl |
| disp, display, spy, quiver | `show`/`disp`; `spy` and `quiver` draw on `ChebAxes` | display.jl |

### @chebfun ODE/PDE methods (src/chebfun/ode/*.jl, src/chebfun/include_ode.jl)

| MATLAB | Julia |
|---|---|
| chebfun.ode113 / ode15s / ode45 | `chebfun_ode113`, `chebfun_ode15s`, `chebfun_ode45` (`t, y = ...; nargout = 2`) |
| chebfun.ode78 / ode89 | `chebfun_ode78`, `chebfun_ode89`: throw `ChebfunError` ("not available": the odesolvers component has no ode78/ode89) |
| constructODEsol, odesol (private static) | `chebfun_constructODEsol`, `chebfun_odesol` |
| bvp4c, bvp5c | `bvp4c(odefun, bcfun, y0::ChebFun, [param], [opts]; nargout)` (and bvp5c) |
| pde15s, pde23t, pdeSolve | `pde15s`, `pde23t`, `pdeSolve` (method of lines with CHEBDOUBLE / TRIGDOUBLE, ode15s / ode23t with a singular mass matrix) |
| pdeset (top level) | `pdeset` |
| quantumstates | `quantumstates([ax,] V, [n], [h], ["noplot"]; nargout)` computes eigenpairs and plots on `ChebAxes` by default |
| deflationFun | `deflationFun(Nu::ChebFun, u, r::ChebFun, ...)` -> CHEBMATRIX version |

### Other

* The earlier run of `tools/compare/cases_chebop.jl` covered 15 MATLAB-vs-Julia cases (linear and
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
* **Automatic vectorization.** `chebop_vectorizeOp` rewrites the lowered
  calls to `*`, `/` and `^` in single-method anonymous operators,
  boundary conditions, and anonymous functions defined inside them.
  It preserves captured values and resolves static parameters from the
  original closure and the call arguments before compiling an opaque
  closure. ChebOp and TreeVar inspect the original function for arity and
  block indexing. The cache accounts for captures, the caller's method
  world and argument types for parametric methods. Numeric powers use
  `mpower`, including literal integer exponents. Chebfun, ADChebfun and
  TreeVar operations continue through their elementwise dispatch.
  Set `N.vectorize = false` before assigning a function to keep its
  original operators. Named helpers retain their own operators. The tests
  check evaluation and handle identity in place of `func2str`.
* **numVars** for `(x, u) -> [u[1] ...; u[3]]` finds the largest constant
  index `k` in `u[k]` in the lowered code of the closure (MATLAB: regexp on
  `func2str`).
* **opShow / display.** Closures have no source text, so `show(N)` prints the
  argument names, the domain and the BCs. `spy` and `quiver` return `ChebAxes`.
  The quiver object in `ax.output`
  exposes `XData`, `YData`, `UData` and `VData`. `quantumstates` accepts
  a `ChebAxes` to keep the plot alongside the eigensolver results, and
  `nargout = 0` returns the axes. The plot uses real representatives of
  complex periodic modes and preserves the computed eigenfunctions in the
  numeric output. Live solver graphics (`pref.plotting`, `followpath` and
  PDE plots) still need figure and update support.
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

## Integration changes

* `src/linop/valsdiscretization.jl` applies the row quadrature weights
  directly to the values of the row chebfun in `outer`. The composition
  discretization clamps with MATLAB-compatible NaN handling before converting
  the interval numbers to Julia indices.
* `src/linop/chebmatrix.jl` dispatches mixed chebfun and ChebMatrix pointwise
  products to the existing blockwise product. Its `cellfun` checks the
  shapes of all converted block arrays. Deflation accepts a chebfun residual
  with a ChebMatrix of known roots, as in MATLAB.
* `src/linop/coeffsdiscretization.jl` enables UMFPACK's iterative refinement
  and maximum-magnitude pivoting within the selected column for square
  ultraspherical systems with supported index types and strided right-hand
  sides. Sparse right-hand sides use ordinary backslash. The dimension-32
  matrices and right-hand sides matched MATLAB to rounding. With a fixed
  two-variable matrix, the infinity-norm residual fell from 2.99e-12 to
  3.89e-16 with refinement.
  Refinement alone left severe pivot growth on other linearizations.
  With the stronger pivot rule, the scalar breakpoint case converged in
  5 Newton steps and the damped system in 10, as in MATLAB R2025a. The
  solutions at x = 1 differed by at most 9e-16 in those two cases.
* `src/plotting/misc.jl` constrains the plot overload of `fill` to the
  documented function-coordinate and color arguments. Numeric dimensions
  now dispatch to Julia's array `fill`, which `repmat` uses.
* `src/plotting/graphics2.jl` disables arrowheads for quiver marker line
  specifications. `src/plotting/recipes.jl` uses the marker and arrowhead
  properties and carries the quantumstates title font size to the backend.
* `src/chebop/ad/treevar_static.jl` handles tuple-valued conditions when
  sorting IVP boundary values. Coupled IVP parsing preserves complex values.
* `src/chebop/ad/adchebfun.jl` multiplies the reciprocal squared norms
  before taking the power, in the same order as MATLAB's AD deflation.
  With roots `1e78` and `2e78`, this preserves the scale in the AD residual
  and Jacobian for both the L2 and H1 norms.
* `mldivide` and `\` share the ChebOp right-hand-side types. The dispatch
  restriction in the WIP was required by the mixed-type methods merged from
  other components. The solve method still chooses time stepping from
  the IVP preferences and passes BVP preferences through unchanged.

Activated integration checks in `test/adchebfun/test_deflationFun.jl`,
`test/chebfun/test_kronOp.jl`, and `test/chebmatrix/test_plot.jl`. The
following ChebOp2 files now run their ChebOp-dependent tests unconditionally.

* `test/chebop2/test_adaptivity.jl`
* `test/chebop2/test_advectionDiffusion1.jl`
* `test/chebop2/test_advectionDiffusion2.jl`
* `test/chebop2/test_backwardsWaveEquation.jl`
* `test/chebop2/test_construction.jl`
* `test/chebop2/test_domain.jl`
* `test/chebop2/test_heatequation.jl`
* `test/chebop2/test_linearKDV.jl`
* `test/chebop2/test_neumann.jl`
* `test/chebop2/test_squarewaveequation.jl`
* `test/chebop2/test_univariate.jl`
* `test/chebop2/test_waveequation.jl`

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
* `Test.detect_ambiguities` found no ambiguity involving the methods changed
  in either review round. The `rhs` of `mldivide(::ChebOp, rhs)` is restricted to
  numbers, arrays, CHEBFUNs and CHEBMATRIX objects.

## Test results

In the initial implementation run, MATLAB R2025a passed the eight targeted
reference files.
The deflation cases passed 2 checks each, pantograph 4, feval2 3,
nonlinSys1Breaks_US 3, nonlinSysDamping_US 2, and scalarODE_breakpoints 4.
The quiver grid, scale and line width and spy block coordinates were also
compared with MATLAB R2025a.

Review round 1 rechecked MATLAB's original `test_autoVectorize` (6/6),
`test_vectorizeOp` (20/20), and `test_deflationFun` (36/36). MATLAB
preserved the coupled complex initial values, rejected unequal products in
both operand orders, and returned a 5-by-5 all-ones NaN composition matrix.
The quiver scale and marker properties and the quantumstates plot bounds,
curve order, and endpoint walls were checked against MATLAB R2025a.

The restored tests retain their MATLAB tolerances. Review round 2 captured
the eight MATLAB draws used by the AD deflation value check to preserve its
absolute `50eps()` tolerance. MATLAB R2025a passed the 36 original deflation
checks and returned `5.000000000008515e-157` for both the residual and
directional Jacobian in the large-root case with either norm. MATLAB also
confirmed vectorization of nested callbacks and the sparse vector and
matrix backslash results.

The focused method-dispatch and nested-vectorization probes passed all
12 checks on each of Julia 1.11.9, 1.12.7, and 1.13.0. They exercised
calls in both older and newer method worlds, including a callback returned
by an outer closure.

Review round 2 verification on Julia 1.13 used
`OPENBLAS_NUM_THREADS=1 julia --project=. --startup-file=no -O0`.

| Suite | Passed | Failed | Errors | Broken |
|---|---:|---:|---:|---:|
| chebop | 639 | 0 | 0 | 0 |
| linop | 101 | 0 | 0 | 0 |
| adchebfun | 379 | 0 | 0 | 0 |
| treeVar | 207 | 0 | 0 | 0 |
| stringParser | 123 | 0 | 0 | 0 |
| odesolvers | 423 | 0 | 0 | 0 |
| chebmatrix | 92 | 0 | 0 | 0 |
| chebop2 | 250 | 0 | 0 | 0 |
| ODE/PDE and kronOp checks | 57 | 0 | 0 | 4 |
| plotting | 177 | 0 | 0 | 0 |

The ODE/PDE and kronOp run included `test/chebfun/test_ivp.jl` (8 passed,
4 broken), `test_bvp4c.jl` (3), `test_bvp5c.jl` (3), `test_kronOp.jl`
(13), `test/misc/test_pde15s.jl` (1) and `test_quantumstates.jl` (29).

### Review round 3

The lowered-closure probes passed on Julia 1.11.9, 1.12.7, and 1.13.0.
They covered an outer closure capturing a type variable, nested generic
callbacks, unbound parameters, variadic signatures and type arguments.
The focused Julia 1.13 run passed all 16 checks, including the ambiguity
scan for vectorization methods. MATLAB R2025a and Julia agree on the
fractional-power operator and solve within `5eps()`. The results for
`0.9^-2` and `7.0^-2` agree bit for bit.

The numerical suites on Julia 1.13 used the same flags as round 2 and
excluded the plotting checks. The 98 numerical ChebOp files passed.

| Suite | Passed | Failed | Errors | Broken |
|---|---:|---:|---:|---:|
| chebop | 633 | 0 | 0 | 0 |
| linop | 101 | 0 | 0 | 0 |
| adchebfun | 379 | 0 | 0 | 0 |
| treeVar | 201 | 0 | 0 | 0 |
| stringParser | 123 | 0 | 0 | 0 |
| odesolvers | 423 | 0 | 0 | 0 |
| chebmatrix | 73 | 0 | 0 | 0 |
| chebop2 | 250 | 0 | 0 | 0 |
| ODE/PDE, kronOp, and quantumstates | 32 | 0 | 0 | 4 |

### Review round 4

Numeric power vectorization converts complex integer bases to floating point
before calling `mpower`, including for array elements. It promotes mixed
real and complex results to a concrete complex element type with the same
broadcast shape. Regressions cover scalar and array powers, a ChebOp
evaluation and solve with a literal negative exponent, and an operator
that applies `svdvals` to a mixed-power matrix.

MATLAB R2025a passed the original `test_vectorizeOp` (20/20) and
`test_autoVectorize` (6/6). It evaluated the complex reciprocal coefficient
exactly and solved for the unit function within `5eps()`. The mixed-power
operator applied to the unit function returned `2.8395401478850966`.

The focused Julia 1.13 run passed all 13 checks. The numerical suite run
used the round 3 flags and passed 2,221 checks, including 639 in ChebOp.
The other suite counts match round 3. The four broken IVP checks require
`ode78` and `ode89`. The modified power methods introduced no ambiguity.

### ChebOp tests by file

All 99 files passed in round 2. The table includes the round 2 plotting
checks for `quiver` and `spy` in `test_quiver.jl` and the round 3 and 4
regressions in `test_autoVectorize.jl` and `test_vectorizeOp.jl`.

| Julia test file | Passed |
|---|---:|
| `test_LorenzIVP.jl` | 1 |
| `test_adjoint.jl` | 19 |
| `test_autoVectorize.jl` | 12 |
| `test_basic_arithmetic.jl` | 9 |
| `test_bc.jl` | 10 |
| `test_bcVectorInput.jl` | 9 |
| `test_bcsyntax.jl` | 1 |
| `test_carrier_C1.jl` | 2 |
| `test_carrier_C2.jl` | 2 |
| `test_carrier_US.jl` | 2 |
| `test_cellOperator.jl` | 1 |
| `test_chap21.jl` | 4 |
| `test_cumsum.jl` | 2 |
| `test_deflate_bratu.jl` | 2 |
| `test_deflate_herceg.jl` | 2 |
| `test_deflate_painleve.jl` | 2 |
| `test_determineDiscretization.jl` | 12 |
| `test_diff.jl` | 4 |
| `test_domain.jl` | 3 |
| `test_eigs_basic.jl` | 4 |
| `test_eigs_drum.jl` | 2 |
| `test_eigs_foxli.jl` | 1 |
| `test_eigs_orrsom.jl` | 6 |
| `test_eigs_periodic.jl` | 4 |
| `test_eigs_piecewise.jl` | 3 |
| `test_eigs_schrodinger.jl` | 1 |
| `test_eigs_system.jl` | 4 |
| `test_eigs_system2.jl` | 6 |
| `test_ellipjODE.jl` | 2 |
| `test_exactInitial.jl` | 4 |
| `test_expm.jl` | 7 |
| `test_feval.jl` | 30 |
| `test_feval2.jl` | 3 |
| `test_firstOrderIntegralEqn.jl` | 2 |
| `test_followpath.jl` | 4 |
| `test_gmres.jl` | 7 |
| `test_initialConditions.jl` | 14 |
| `test_intops.jl` | 10 |
| `test_ivp.jl` | 9 |
| `test_ivp_chebmatrix_syntax.jl` | 6 |
| `test_jump_scaled.jl` | 1 |
| `test_jumps_manual.jl` | 5 |
| `test_linearInit.jl` | 6 |
| `test_linearScalarODEs.jl` | 14 |
| `test_linearSystem1.jl` | 21 |
| `test_linearSystem2.jl` | 12 |
| `test_linearizationDimensions.jl` | 8 |
| `test_linearize.jl` | 9 |
| `test_linearize_init_fails.jl` | 7 |
| `test_manualNewton.jl` | 1 |
| `test_matrix.jl` | 8 |
| `test_maxnorm.jl` | 6 |
| `test_minres.jl` | 5 |
| `test_mtimes.jl` | 7 |
| `test_multOutputs_simplify.jl` | 3 |
| `test_multipleOutputs.jl` | 16 |
| `test_nonlinSys1Breaks_C1.jl` | 3 |
| `test_nonlinSys1Breaks_C2.jl` | 3 |
| `test_nonlinSys1Breaks_US.jl` | 3 |
| `test_nonlinSys1_C1.jl` | 2 |
| `test_nonlinSys1_C2.jl` | 2 |
| `test_nonlinSys1_US.jl` | 2 |
| `test_nonlinSys2_C1.jl` | 2 |
| `test_nonlinSys2_C2.jl` | 2 |
| `test_nonlinSys2_US.jl` | 2 |
| `test_nonlinSysDampingBreaks_C1.jl` | 3 |
| `test_nonlinSysDampingBreaks_C2.jl` | 3 |
| `test_nonlinSysDampingBreaks_US.jl` | 3 |
| `test_nonlinSysDamping_C1.jl` | 2 |
| `test_nonlinSysDamping_C2.jl` | 2 |
| `test_nonlinSysDamping_US.jl` | 2 |
| `test_null.jl` | 39 |
| `test_pantograph.jl` | 4 |
| `test_paramODE.jl` | 2 |
| `test_paramODE_inBCs.jl` | 4 |
| `test_paramODE_linearization.jl` | 16 |
| `test_paramODE_nonlin_C1.jl` | 1 |
| `test_paramODE_nonlin_C2.jl` | 1 |
| `test_paramODE_nonlin_US.jl` | 1 |
| `test_pcg.jl` | 7 |
| `test_periodic.jl` | 41 |
| `test_periodic_nonlin.jl` | 13 |
| `test_periodic_system.jl` | 22 |
| `test_promote_functional.jl` | 10 |
| `test_quiver.jl` | 21 |
| `test_scalarODE.jl` | 3 |
| `test_scalarODE_breakpoints.jl` | 4 |
| `test_scalarODE_damping.jl` | 3 |
| `test_scalarODE_sign.jl` | 4 |
| `test_shortPulses.jl` | 3 |
| `test_stringConstructor.jl` | 4 |
| `test_svds.jl` | 2 |
| `test_system3.jl` | 1 |
| `test_uminusOp.jl` | 4 |
| `test_undampedNewton.jl` | 1 |
| `test_vdpIVP.jl` | 2 |
| `test_vectorizeOp.jl` | 47 |
| `test_wronskian.jl` | 4 |
| `test_zerothOrder.jl` | 3 |
