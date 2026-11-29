# NOTES: chebop2 component

Port of the MATLAB class @chebop2 (28 files) to `src/chebop2/`, with the
30 tests of tests/chebop2 in `test/chebop2/`.

## Files

| file | contents |
|------|----------|
| types.jl | `mutable struct ChebOp2` (fields domain, op, ubc, lbc, rbc, dbc, dim, scale, coeffs, rhs, xorder, yorder, U, S, V; `nothing` = MATLAB `[]`), `copy` |
| chebop2.jl | chebop2.m constructor `chebop2(op[, dom])`, `chebop2(dom)`, `chebop2()` (operator coefficients by AD with ADCHEBFUN2, rhs extraction, separable form for `(x, y, u)` operators, x/y orders, experimental warning); set.m (`set(N, prop, val, ...)` and `N.prop = val` = subsasgn, incl. `N.bc`); get.m; subsref.m (`N(m, n)`, `N(n)` discretization matrices, `N(f)` forward application); display.m (`show`); laplace.m (`chebop2_laplace`), setupLaplace.m (`chebop2_setupLaplace`) |
| arith.jl | plus.m, minus.m, uminus.m, uplus.m (and `+`, `-`), mtimes.m (`N * u` with a CHEBFUN2, `N * c`, `c * N`), rank.m |
| solvers.jl | static `chebop2_adi`, `chebop2_fadi`, `chebop2_adiShifts`, `chebop2_bartelsStewart` (with qzsplit/reform) |
| bc.jl | static `chebop2_createBC`, `chebop2_constructBC` (with resize/chebValues), `chebop2_checkBC` (getBC, checkCorners, interpBC), `chebop2_recoverCoeffs` |
| discretize.jl | static `chebop2_discretize` (unconstrainedMatrixEquation, canonicalBC, nonsingularPermute, zeroDOF, corner checks) |
| separableFormat.jl | static `chebop2_separableFormat` (tensor-train splitting of the PDO), `chebop2_truncate` |
| solve.jl | mldivide.m (`N \ f`, `mldivide(N, f, m, n)`), solvepde.m (adaptive and fixed-size solves, resolveCheck, updateTolerance), static `chebop2_denseSolve` (fast Poisson, rank-1, rank-2 generalized Sylvester, rank-k Kronecker; imposeBoundaryConditions, isPoisson) |
| ../compat/extra_chebop2.jl | MATLAB built-ins: `lyap(A, B, C)` (Control System Toolbox Sylvester solver; Bartels-Stewart via LAPACK trsyl, Julia's `sylvester`), `mqz(A, B)` (MATLAB `qz`, default complex mode, LAPACK zgges), `mrank(A)` (MATLAB `rank` tolerance `max(size(A))*eps(norm(A))`) |

Static methods are named `chebop2_<meth>`; the ones chebfun2's poisson
calls exist with the MATLAB-mirroring signatures: `chebop2_setupLaplace(dom)`,
`chebop2_adiShifts(a, b, c, d, tol) -> (p, q)`, `chebop2_adi(A, B, F, p, q)`,
`chebop2_fadi(A, B, M, N, p, q) -> (UX, DX, VX)`,
`chebop2_bartelsStewart(A, B, C, D, E, xsplit, ysplit)`, and `mldivide(N, f)`.
`chebfun2deriv` is declared in chebop2.m but has no implementation file in
MATLAB; not ported.

## Tests

`OPENBLAS_NUM_THREADS=1 julia --project=. test/chebop2/runtests.jl`
(fresh julia): **103 passed, 37 broken, 0 failed** (3 min 52 s including
compilation).  MATLAB R2025a + Chebfun passes all 30 files.

| file | result | note |
|------|--------|------|
| test_BartelsStewart | 5 pass | uses MATLAB's `rng(0); rand(n)` matrices (test/chebop2/matlab_rand.jl: MT19937 + genrand_res53, checked against MATLAB's first value); with other random matrices ~40% of 10 x 10 draws fail the first tolerance in MATLAB too |
| test_adtest, test_basicArithmetic, test_battery, test_bc, test_eulerTricomi, test_generalVariableCoefficients, test_helmholtz, test_linearSchrodinger, test_plus, test_rhs, test_rhs2, test_schrodinger, test_separableFormat, test_subsref, test_transport, test_weakcornersingularities, test_withoutAD | all pass | |
| test_construction | 4 pass | the unchecked Neumann solve runs only when chebop exists |
| test_domain | 9 pass, 1 broken | pass(10) Robin bc `(x, u) -> u + 2.1*diff(u) - ...` needs chebop |
| test_univariate | 2 pass, 2 broken | comparison with `chebop(...) \ 0` needs chebop |
| test_heatequation | 1 pass, 3 broken | comparisons with pde15s need chebop's `pdeset`/`pde15s` |
| test_advectionDiffusion2 | 1 broken | pde15s (chebop) |
| test_adaptivity (10), test_advectionDiffusion1 (1), test_backwardsWaveEquation (1), test_linearKDV (4), test_neumann (6), test_squarewaveequation (3), test_waveequation (5) | broken | boundary conditions `(x, u) -> ...` need `linearize(chebop(bc, dom), [], [], 0, 0)` (constructBC/checkBC), advectionDiffusion1 also pde15s |

The broken checks are guarded with `isdefined(Chebfun, :chebop) &&
isdefined(Chebfun, :linearize)` (resp. `:pdeset`), so they switch on by
themselves when chebop is merged.  **Verified**: with the chebop branch
`worktree-agent-aa9d5114837c72428` merged (a temporary, uncommitted merge
exported to a scratch copy), all of them pass: adaptivity 10/10,
advectionDiffusion1 61/61, advectionDiffusion2 51/51,
backwardsWaveEquation 1/1, construction 4/4, domain 10/10, heatequation
4/4, linearKDV 4/4, neumann 6/6, squarewaveequation 3/3, univariate 4/4,
waveequation 5/5.  (No method conflicts between chebop and chebop2.)

test/chebfun2/test_poisson.jl: the 9 checks that were `@test_broken`
("needs chebop2") now pass; switched to `@test` (9/9).  Whole chebfun2
suite with this branch: 581 passed, 9 broken, 1 error; the error is an
"Unexpected Pass" of test_integralEqns.jl:39 (`fred(K, domain([-1, 1]))`,
marked broken "needs linop/chebop"), which now works because linop is in
main -- not related to chebop2, left for the chebfun2 owner/integrator
(switch that `@test_broken` to `@test`).

## Agreement with MATLAB

tools/compare/cases_chebop2.jl (18 cases: operator coefficients and orders,
discretization matrices `N(m, n)` (constant and variable coefficients),
separable-form singular values, ADI shifts, Bartels-Stewart, Dirichlet
Laplace (fast Poisson path), Helmholtz, Euler-Tricomi, transport, heat,
general variable coefficients, fixed-size solve, LYAP (rank-2 non-split),
rank-3 Kronecker solve, fixed-size Poisson, complex Schrodinger) agrees with
MATLAB R2025a to 4e-15 relative, with identical discretization sizes.
ADI shifts are bitwise identical.

Known difference: for Laplace problems solved by the fast Poisson path the
adaptive Dirichlet-data check of solvepde (`norm(lval' - lbc_cfs) < tol`
with `tol = 1e-14`) sits at rounding-noise level, so the final
discretization size can differ: test_battery case 1 gives 33 x 65 here and
33 x 33 in MATLAB, case 2 65 x 65 here and 257 x 257 in MATLAB (cases 3, 4,
test_rhs, test_bc, test_domain sizes agree).  Traced: the boundary data,
ADI shifts and interpolant g agree to 2e-16, chebop2_adi on identical
inputs agrees to 3e-14 with MATLAB's adi; the noise comes from `lap(g)`
(second derivatives of a degree-32 interpolant amplify 1e-16 differences to
~1e-12) and is of the same size as the differences between MATLAB's own
three Poisson methods (adi 1.9e-15, fadi 4.5e-15, bartelsStewart 1.1e-14
on the 33 x 33 problem).  Solutions agree to the test tolerances.

## Needed from other components

* chebop (`worktree-agent-aa9d5114837c72428`): `chebop(op, dom)` and
  `linearize(N, u, x, linCheckFlag, paramReshapeFlag)` (called as
  `linearize(chebop(bc, dom), nothing, nothing, 0, 0)` by constructBC and
  checkBC for boundary conditions `(x, u) -> ...`); `pdeset`, `pde15s` and
  `chebop(...) \ f` in tests.  Already present on that branch and verified
  (see above); 37 checks switch on after the merge.
* linop (merged): `ultraS_convertmat`, `ultraS_diffmat`, `ultraS_multmat`,
  LinOp `diffOrder`/`domain`, `L * u` (chebmatrix mtimes), `chebmatrix`.
* chebfun2: `adchebfun2` (jacobians), `chebfun2_poisson`, `coeffs2`,
  `chebcoeffs2`, `cdr`, `chebfun2_vals2coeffs`, `length(f; nargout=2)`,
  outer products `chebfun * chebfun'` (test_separableFormat).

## Deviations from MATLAB and why

* Value semantics: `M = N` aliases a Julia ChebOp2; tests use `copy(N)`
  where MATLAB relies on copies (test_battery).  `N.lbc = val` etc. go
  through `set` (MATLAB subsasgn) via `setproperty!`; internal code assigns
  fields with `setfield!` (MATLAB's built-in assignment inside class
  methods).  `set(N, ...)` returns a modified copy.
* MATLAB cell arrays are `Matrix{Any}` (`nothing` = `[]`); a cell array of
  numbers is still a "cell" (MATLAB iscell), e.g. `N.U = Any[0 1; 0 0; 1 0]`.
* MATLAB `nargin(fh)` -> the number of arguments of the Julia function
  (`_chebop2_nargin`): `u -> ...` (1) is constant coefficient,
  `(x, y, u) -> ...` (3) variable coefficient, boundary conditions
  `y -> ...` / `sin` (1) become CHEBFUNs, `(x, u) -> ...` (2) go to the solver.
* `cell2mat` of a jacobian with CHEBFUN2 entries errors in MATLAB (caught);
  here `_chebop2_cell2mat` returns `nothing` and the cell array is kept.
  (MATLAB's cell2mat of a cell holding only CHEBFUN2s returns a CHEBFUN2;
  that never happens for operator jacobians that also have number entries,
  and is not reproduced.)
* MATLAB's built-ins: `lyap` (Control System Toolbox, present in the
  reference installation, so MATLAB's denseSolve uses it for rank-2
  operators without even/odd splitting) is implemented with Julia's
  `sylvester` (Bartels-Stewart, LAPACK trsyl); `qz` (default complex
  mode) with `schur(complex(A), complex(B))` (zgges), MATLAB `Q = F.Q'`;
  `rank` with MATLAB's tolerance.  Triangular solves in bartelsStewart use
  `UpperTriangular` (MATLAB's `\` detects triangularity).  Sparse solves
  use UMFPACK (MATLAB: banded/UMFPACK), so results differ at rounding level.
* plus.m: MATLAB replaces empty cells with zeros using brace indexing even
  for numeric coefficient matrices, which errors when two constant
  coefficient operators are added (checked: "Brace indexing is not
  supported"); the port only does it for cell arrays.  mtimes.m with a
  scalar multiplies a cell array of coefficients entrywise (MATLAB
  `u*N.coeffs` errors for cells).  The domain check of plus.m compares
  `N1.domain` with itself in MATLAB (never errors); ported as is.
* The constructor's loop removing tiny coefficients of cell arrays runs
  only over the last entry in MATLAB (`for jj = size(A, 1)`); ported as is.
* Even discretization sizes (after removing boundary rows) make
  `qzsplit`/`reform` fail with a dimension mismatch, in MATLAB and here
  (e.g. `mldivide(N, 0, 20, 30)` for a Helmholtz operator).
* display: Julia cannot print the source of an anonymous function
  (MATLAB `func2str`); `show` prints `string(op)`.
* `mtimes(N, x)` for unsupported `x` is a MethodError (MATLAB:
  CHEBFUN:CHEBOP2:mtimes:badInput).  `N \ f` accepts numbers, CHEBFUN2s,
  CHEBFUNs and functions of (x, y), as MATLAB's solvepde.
* `chebfun2deriv` (declared in chebop2.m, no MATLAB implementation) is not
  ported.
