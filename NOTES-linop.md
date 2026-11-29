# NOTES: linop component

Port of @linop, @chebmatrix, @linBlock, @operatorBlock, @functionalBlock,
@blockFunction, @blockCoeff, @linopConstraint, @opDiscretization,
@valsDiscretization, @chebcolloc, @chebcolloc1, @chebcolloc2, @trigcolloc,
@coeffsDiscretization, @ultraS, @trigspec, @chebdouble -- and @cheboppref
(see below).  Code in `src/linop/`, tests in `test/{linop,chebmatrix,
functionalBlock,operatorBlock,trigspec}/`, MATLAB comparison cases in
`tools/compare/cases_linop.jl`.

## Files

| file | MATLAB |
|------|--------|
| types.jl | all type definitions (`LinBlock`, `OperatorBlock`, `FunctionalBlock`, `BlockFunction`, `BlockCoeff`, `AbstractChebMatrix`, `ChebMatrix`, `LinOp`, `LinopConstraint`, `OpDiscretization` > `ValsDiscretization` > `ChebColloc` > `ChebColloc1/2`, `TrigColloc`; `CoeffsDiscretization` > `UltraS`, `TrigSpec`; `ChebDouble`; `ChebopPref`) |
| cheboppref.jl | @cheboppref (constructor, setDefaults, getFactoryDefaults, parseDiscretization/HappinessCheck/IVPsolver, display) |
| linblock.jl | @linBlock, @operatorBlock (+ statics `operatorBlock_diff/cumsum/eye/zeros/mult/outer/fred/volt/compose`), @functionalBlock (+ statics `functionalBlock_feval/eval/sum/inner/dot/zero/jump/jumpAt`) |
| blockfunction.jl, blockcoeff.jl | @blockFunction (incl. fred.m, volt.m), @blockCoeff |
| chebmatrix.jl | @chebmatrix (all methods except plotting) |
| linopconstraint.jl | @linopConstraint |
| linop.jl | @linop: constructor, primitiveOperators/Functionals, addbc, addConstraint, addContinuity, deriveContinuity, getProjOrder, mpower, feval (deprecated realization `L(n)`), disp, fitBCs, linsolve, mldivide |
| eigs.jl | linop eigs, expm, null, svds, polyeigs, wronskian, gmres |
| linopadjoint.jl | linop/linopAdjoint |
| opdiscretization.jl | @opDiscretization (extractBlock, getConstraints, getDimAdjust, getProjOrder, mat2fun, mat2poly, matrix, merge, partition, testConvergence, whichInterval) |
| valsdiscretization.jl | @valsDiscretization, @chebcolloc, @chebcolloc1, @chebcolloc2, @trigcolloc |
| coeffsdiscretization.jl | @coeffsDiscretization, @ultraS, @trigspec |
| chebdouble.jl | @chebdouble (the methods not overridden by @trigdouble are also defined for core's `TrigDouble`) |

## Naming / conventions

* Static methods: `operatorBlock_diff(dom, m)`, `functionalBlock_eval(dom)`,
  `linop_primitiveOperators(dom)`, `ultraS_multmat`, `ultraS_convertmat`,
  `ultraS_diffmat`, `trigspec_multmat`, `trigspec_diffmat`,
  `coeffsDiscretization_sptoeplitz`, `valsDiscretization_points`,
  `opDiscretization_getDimAdjust/getProjOrder`, `cheboppref_setDefaults`, ...
  (`chebcolloc1/2.diffmat/cumsummat` and `trigcolloc.diffmat` are the existing
  toplevel `chebcolloc1_diffmat` etc.)
* Discretization "handles" (`pref.discretization`) are the lowercase
  constructors `chebcolloc1`, `chebcolloc2`, `trigcolloc`, `ultraS`,
  `trigspec`; the types are also callable with 0-3 arguments
  (`TrigColloc(source, dim, dom)`, as returned by `returnValsDisc(TrigTech)`).
  `returnTech(disc)` returns the tech type.  The default `"values"`/`"coeffs"`
  strings are resolved as in MATLAB (chebmatrix/matrix).
* CHEBMATRIX indexing: MATLAB `A{i,j}` -> `A[i, j]` (block), `A(i,j)` ->
  `A(i, j)` (sub-CHEBMATRIX), `A{k} = B` -> `A[k] = B`, `A(k) = B` ->
  `A = subsasgn(A, "()", k, B)`.  `A.diffOrder`, `A.isNotDiffOrInt`,
  `A.iszero`, `A.isFunVariable` work.  `L(n)` for a LINOP is the deprecated
  realization `feval(L, n)`.
* MATLAB `[A, B; C, D]` is `[A B; C D]` (hcat/vcat/hvcat methods for any
  argument list with a linop-type object in the first four positions; rows
  without linop objects are concatenated by the CHEBFUN/Base methods, as
  MATLAB's dispatch does).  Any LinOp argument makes the result a LinOp.
* nargout: `eigs(...; nargout=2)` returns `(V, D)`; `svds(...; nargout=3)`
  `(U, S, V)`; `matrix(disc; nargout=5)` `(M, P, B, A, PS)`;
  `linsolve(...; nargout=3)` `(u, disc, converged)`; `deal(X; nargout=k)`;
  `linopAdjoint` always returns the 5-tuple `(Lstar, op, bcOpL, bcOpR, bcOpM)`.
* Products of CHEBMATRIX objects whose result consists only of numbers are
  numeric matrices (also 1x1).

## Tests (all ported test files)

Results with main merged at 6d075ee (+ this branch):

| dir | result |
|-----|--------|
| test/operatorBlock | 12 pass |
| test/functionalBlock | 11 pass |
| test/trigspec | 4 pass (test_multmat) |
| test/chebmatrix | 73 pass, 4 broken (test_plot, test_plotcoeffs, test_waterfall: plotting component; test_plot also needs chebop eigs) |
| test/linop | 97 pass, 0 fail (all 27 files: chebmatrix, coeffs, concatenation, discretization, eigs, eigsGeneralized, eigsGeneralizedSys, eigsPiecewise, eigsRayleigh, expm, feval_lr, fitBCs, functionals, functionForm, integralops, iszero, linearsystems, linjump, linopAdjoint, linop, mult_op, oldschool, operarith, periodicbvp, svds, systemapply, times) |

Test adaptations: MATLAB `{...}` cell arrays -> `Any[...]`, `num2cell(r)` ->
`Matrix{Any}(r)`, `@times` on doubles -> `(a, b) -> a .* b`, MATLAB 1x1
numeric results of CHEBMATRIX products are indexed with `[1]` before `abs`,
`eye(d)` of a @domain is `Chebfun.eye(d)` (not exported).  Tolerances are
MATLAB's.  (Some MATLAB `pass` vectors are checked as one
`@test all(err .< tol)`.)

## Comparison with MATLAB (tools/compare/cases_linop.jl, tol 1e-13)

Latest run: 21 of 27 cases within 1e-13 (fitBCs exact); the 6 others are
the collocation linsolve/eigs rounding differences and the expm cases
explained below.

All discretization matrices (chebcolloc1/2 with breakpoints and systems,
ultraS with multiplication operators, fred, volt, cumsum, trigcolloc,
ultraS/trigspec multmat, convertmat), toCoeff, ultraS/trigcolloc/Fredholm
linsolve, linsolve with jump conditions, svds, fitBCs agree with MATLAB to
<= 1e-14 relative; all solution lengths agree (linsolve 24/24/24 on the
test_linearsystems problem for chebcolloc2/ultraS/chebcolloc1, eigs 32/32,
expm 74 when the initial condition has MATLAB's length).  Remaining
differences:

* chebcolloc linsolve / eigs: values differ by 1e-13 .. 2e-11 relative
  although the discretization matrices are bitwise identical: the dense LU
  (MATLAB: MKL getrf) and the QZ eigenvalues (MKL ggev) of these
  ill-conditioned collocation matrices differ from OpenBLAS/reference LAPACK
  at rounding level.  ultraS results agree to ~1e-16.
* MATLAB's eig(A, B) for real A, B returns complex eigenvalues as exact
  conjugate pairs (reference LAPACK xGGEV does not: the two betas of a pair
  differ); `_eigs_eig` builds exact pairs from the first value of each
  pair, so that the eigenvalue ordering (sort by abs, then angle) is
  MATLAB's.  (Needed by test_eigsGeneralizedSys.)
* expm test problem: `sin(exp(x)).*(pi^2-x.^2)` on [-pi, pi] has length 92
  in Julia, 91 in MATLAB, because `exp(x)` (arith group, chebfun compose)
  gives length 21 in Julia but 32 in MATLAB for `x = chebfun('x', [-pi pi])`.
  This is outside linop (reported to the integrator); with it, the expm
  solution has length 73 instead of 74.

## Deviations from MATLAB (and why)

* `chebmatrix/identity` is `chebmatrix_identity(A)`: extending
  `Base.identity` breaks Julia's own lowering (comprehensions call
  `Base.identity`).
* MATLAB's `linsolve`, `eigs`, `expm`, `null` need a CHEBOPPREF; without one
  MATLAB errors.  Here `linsolve`/`L\f`/`eigs` without prefs use
  `cheboppref()` with "values" -> chebcolloc2 and "coeffs" -> ultraS.
* MATLAB `[V, D] = eig(full(PA), full(PB))` -> LAPACK `ggev!` with exact
  conjugate pairs (above).  The "experimental" sparse `eigs` branch of
  MATLAB for discretizations > 2000 is not ported (throws).
* `linopAdjoint`: the operator handle `op` and the BC handles are Julia
  closures evaluating the same terms in the same order as MATLAB's
  EVAL-built strings.  MATLAB obtains the adjoint constraints by
  `linearize(chebop(...))` of these handles; here the constraint functionals
  (`E(a)*D^k` with the same coefficients, rows ordered lbc, rbc, bc as in
  linearize) are built directly, so linopAdjoint/svds do not depend on the
  chebop component.  MATLAB's `rref` (a MATLAB built-in) is implemented from
  the textbook algorithm (`_linop_rref`).
* fitBCs: MATLAB's `B\b` for the rectangular B returns the *basic* QR
  solution; Julia's `\` returns the minimum-norm solution.
  `_linop_mldivide` implements MATLAB's behaviour (QR with column pivoting).
* `functionalBlock_feval` accepts a vector of locations (as MATLAB: the
  domain check is elementwise `|` followed by MATLAB's `if`, i.e. it errors
  only if all locations are outside; applied to a CHEBFUN it gives the vector
  of values; discretizations of such functionals error as in MATLAB).
  `operatorBlock_mult(u)` of numeric `u` is MATLAB's `diag(u)` (a scalar
  stays a scalar).
* `functionalBlock_feval` converts the location to Float64 (Julia's `pi`
  would otherwise compare as the exact irrational: `pi > Float64(pi)`).
* `linop/feval` 'oldschool': as MATLAB.  `linop/spy`, `chebmatrix/spy` and
  the plotting methods (plot, plotcoeffs, waterfall, loglog, semilogx,
  semilogy) are not ported (plotting component).
* User kernels of fred/volt are evaluated pointwise (`(x, y) -> ...`), or
  vectorised if `VecOp`/"onevar" (DESIGN 4).
* `trigcolloc/toFunctionOut` and `trigspec/toFunctionOut`: the MATLAB loops
  `for k = 1:numel(values)` (repeating the truncation for every entry) are
  kept as in MATLAB.

## @cheboppref

@cheboppref belongs to the chebop component in DESIGN.md but is needed by
every linop solver, so it is ported here (`src/linop/cheboppref.jl`:
`ChebopPref <: ChebPref`, `cheboppref`, `cheboppref_setDefaults`,
`cheboppref_getFactoryDefaults`, `cheboppref_factoryDefaultPrefs`,
`cheboppref_parseDiscretization/HappinessCheck/IVPsolver`).  The chebop
component must not define it again.  `ivpSolver` defaults to
`chebfun_ode113` if that function exists at run time (else the string
"ode113"); `happinessCheck` defaults to the chebtech `standardCheck`.
Assigning `pref.discretization = "collocation"` etc. converts (with the
deprecation warning) as MATLAB's subsasgn does.  `copy(p)` copies (MATLAB
value semantics).

## Hooks for the chebop component

* `linop(M)`, `addbc`, `addConstraint`, `addContinuity`, `addGivenJumpAt`,
  `deriveContinuity`, `L.constraint`/`L.continuity` (`LinopConstraint` with
  `functional::ChebMatrix` and `values::Vector`), `uminus(::LinopConstraint)`,
  `append(C, func, val)`, `linsolve(L, f, [disc,] prefs; nargout = 3)`,
  `eigs`, `expm`, `null`, `svds`, `fitBCs(L, prefs)`, `matrix(A, dim,
  prefs; nargout)`, `toFunction`, `toCoeff`, `iszero(::ChebMatrix)`,
  `getDiffOrder`, `isNotDiffOrInt`, `blockSizes`, `isFunVariable`,
  `chebmatrix(...)`, `deal`, `deflationFun`, `pde15s/pde23t` for CHEBMATRIX
  initial data (call the chebfun versions, to be ported by the ode/chebop
  groups).
* `chebdouble` for pdeSolve.

## Needed from other components

* plotting: CHEBMATRIX plot/plotcoeffs/waterfall/loglog/semilogx/semilogy
  (tests marked `@test_broken`).
* chebop: `chebop`/`eigs(chebop)` (test_plot second half, `@test_broken`).
* arith: `exp(chebfun('x', [-pi pi]))` length 21 vs MATLAB 32 (see above).
