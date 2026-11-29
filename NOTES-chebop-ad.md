# NOTES: chebop component, group *ad* (@adchebfun, @treeVar, @stringParser)

Files: `src/chebop/types_ad.jl` (types `ADChebfun`, `TreeVar`),
`src/chebop/include_ad.jl` (sources + exports), `src/chebop/ad/`:

| file | MATLAB |
|------|--------|
| `adchebfun.jl` | @adchebfun/adchebfun.m (all methods), domain.m, private updateDomain/vectorizeOp |
| `adchebfun_testing.jl` | taylorTesting.m, taylorTestingBinary.m, testUnary.m, valueTesting.m, valueTestingBinary.m |
| `treevar.jl` | @treeVar/treeVar.m (all methods), univariate.m, bivariate.m |
| `treevar_static.jl` | expandTree.m, splitTree.m, tree2infix.m, toAnon.m, toRHS.m, toFirstOrder.m, sortConditions.m, printTree.m, plotTree.m |
| `stringparser.jl` | @stringParser: stringParser.m, str2anon.m, lexer.m, parser.m, tree2prefix.m, pref2inf.m, parSimp.m, splitTree.m, splitTreeEIG.m, splitTreePDE.m |

## API (for the chebop group)

* `adchebfun(u)`, `adchebfun(c, dom)` (number), `adchebfun(op, args...)`.
  Fields `func`, `jacobian`, `linearity`, `domain`, `jumpLocations`.
  MATLAB ADCHEBFUN arrays (`[diff(u)+v; u]`) are `Vector{ADChebfun}` (Base
  `vcat`).  `seed(u, k, v)` (v: Bool vector, Bool, or block count),
  `get(Nu, "jacobian")` / `get(Nu, "func")` / `get(Nu, "linearity")` (vertical
  concatenation over the array: `_linop_vcat` for linop blocks, chebfun
  vertcat (CHEBMATRIX) for CHEBFUNs, a vector for numbers),
  `get(Nu, prop, k)`, `getElement(Nu, k)`, `isLinear(f)`, `numel`.
  All MATLAB methods: elementary functions (MATLAB names, `acosd`, `sinc`,
  `pow2`, `erfcx`, ...), `airy(k, f)`, `besselj(nu, f)`,
  `ellipj(f, m; nargout)`, `plus/minus/times/rdivide/power/mtimes/mrdivide`
  (+ Julia operators and eager broadcasting `u .* v`, `sin.(u)`, `u .^ 2`),
  `diff`, `cumsum`, `sum(f[, a, b])`, `integral`, `mean`, `cumprod`, `prod`,
  `feval(f, x[, dir])` / `f(x)` (non-numeric x: `compose`), `compose`,
  `deriv`, `fred`, `volt`, `jump`, `norm`, `innerProduct`, `deflationFun`,
  `hscale`, `vscale`, `domain`; `abs` and `heaviside` throw (not Frechet
  differentiable).
* `treeVar(IDvec, dom)`, `treeVar()`; `treeVar_toFirstOrder(funIn, rhs, dom[,
  numArgs, cellArg])` returns `(funOut, indexStart, problemDom, coeffs,
  totalDiffOrders)` with `funOut(t, u)` returning a Vector;
  `treeVar_sortConditions(funIn, dom, maxDiffOrders)`;
  `treeVar_printTree(tree)` / `print(t)` (returns the string);
  `treeVar_plotTree(tree)` (layout; RecipesBase recipes for `TreeVarPlot` and
  `TreeVar`).  `Chebfun._treeVar_nargin(f)` is MATLAB `nargin(f)` for Julia
  functions (negative for varargs).
* `stringParser_str2anon(str, problemType[, fieldType]; nargout=1|6)` gives
  exactly MATLAB's strings; `stringParser_parSimp(str)`;
  `stringParser_anon2fun(anFunString)` (MATLAB `eval(anF)`: a Julia function
  with the same number of arguments, MATLAB semantics) and
  `stringParser_str2fun(str, problemType="bvp", fieldType=nothing)` for
  `chebop("u'' + u")` (MATLAB: `op = eval(stringParser.str2anon(op, 'bvp', 'de'))`).

## Tests

Run `OPENBLAS_NUM_THREADS=1 julia --project=. test/<dir>/runtests.jl`.

* test/adchebfun (26 files, ports of tests/adchebfun): 362 pass, 2 broken.
  All files pass except:
  - test_deflationFun: the value test (row 1 of testUnary) evaluates the
    deflation functions on CHEBFUNs: **needs chebop (ode group):
    chebfun/deflationFun** (`@test_broken`; the test switches to the full
    MATLAB check automatically when a `deflationFun(::ChebFun, ::ChebFun, ...)`
    method exists).  The Taylor and linearity checks pass.
  - test_cumsumDiffSumMean, case `deriv(u, 0:0.01:0.1, 2)`: **needs linop:
    `functionalBlock_feval` with a vector of locations** (MATLAB checks the
    domain with an elementwise `|`; the Julia port uses scalar `<`/`||`, and
    `_cm_plus` / `_cm_uminus` of blockFunction would also need vectors).
    Marked `@test_broken`.
* test/treeVar (7 ports + test_toFirstOrder_matlab.jl): all pass (207).
  test_printTree also checks the printed strings against MATLAB R2025a;
  test_plotTree checks the layout and applies the recipes (no backend).
* test/stringParser (ports of tests/chebgui/test_stringParser.m,
  test_parSimp.m, test_multipleOutputs.m; plus test_str2anon_matlab.jl with
  30 further strings compared with MATLAB R2025a, and test_anon2fun.jl for
  the evaluation of the strings with CHEBFUN, ADCHEBFUN and TREEVAR
  arguments): all pass (123).
* Spot checks against MATLAB R2025a: ADCHEBFUN values/derivatives of
  composite expressions agree to ~1e-15 (rel.), linearity flags identical;
  toFirstOrder systems and coefficients agree to 1e-15.

Infrastructure: added "stringParser" to TEST_COMPONENTS in test/runtests.jl.

## Requests to other components

* linop: `functionalBlock_feval` with vector locations (see above).
  `operatorBlock_mult(u::Number)` returns a 1x1 matrix; MATLAB `diag(u)` of a
  scalar is the scalar (the ad code uses its own `_adchebfun_mult`, so no
  change is needed for this group).
* chebop (ode group): `deflationFun(::ChebFun, ...)` (chebfun/deflationFun.m).
* plotting: ADCHEBFUN `plot`, `loglog`, `semilogx`, `semilogy` simply plot
  `f.func` (MATLAB forwards `varargin`); treeVar `plot(t)` is the recipe for
  `treeVar_plotTree(t.tree)`.  Not defined here to avoid creating a second
  `plot` function before the plotting component is merged.

## Deviations from MATLAB

* Value semantics: methods work on `copy(f)`; `updateDomain` copies the
  jacobian before setting its domain.
* The derivative formulas are written with a small wrapper (`_ADX`) whose
  operators are MATLAB elementwise operations on CHEBFUNs or numbers (MATLAB
  scalar semantics: complex results outside the real domain, libm `pow`).
* Functions with several outputs: `ellipj(f, m; nargout=3)`; the testing
  methods call functions with `numOut > 1` as `f(u; nargout=numOut)`.
* taylorTesting/valueTesting use `seedRNG(6179)` with Julia's RNG (different
  random test functions than MATLAB; the expected orders are unaffected).
* `MATLAB toAnon/toRHS` EVAL infix strings: the port builds the same strings
  (valid Julia syntax), parses them with `Meta.parse` and interprets them
  (`u(k)` indexing, `coeffs{k}`, MATLAB-semantics scalar functions); no
  `eval` into the module.
* MATLAB `vectorize` and `symvar` are reimplemented (documented behaviour,
  verified against MATLAB: symvar excludes only i, j, pi, inf, nan, eps).
* MATLAB quirks reproduced on purpose: expandTree's unary branch fails with
  MATLAB:UndefinedFunction (MATLAB calls the static method unqualified);
  expandTree's `+1` on a split diffOrder; acceptedCondition checks the right
  subtree twice; vectorizeOp converts numbers to ADCHEBFUNs with identity
  derivative; feval with a direction evaluates FUNC without the direction;
  the parser stack merges struct fields (`nothing` for MATLAB `[]`);
  the lexer rejects two independent variables also for PDEs.
* printTree: for a CHEBFUN leaf MATLAB `fprintf`s the line and appends its
  byte count to the string; the port appends the line.
* `print(t::TreeVar)` returns the string (MATLAB `s = print(t)`).
