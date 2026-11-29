# NOTES: chebfun group "struct"

Port of the @chebfun "struct" methods (DESIGN.md 1b), the top-level
quasimatrix / chebvar / isSubset / explain, and the @domain class.

## Files

`src/chebfun/include_struct.jl` (exports) includes `src/chebfun/struct/`:

| file | MATLAB |
|------|--------|
| `domain.jl` | @domain: `Domain <: AbstractVector{Float64}`, constructor `domain(a, b, ...)`, `validate`, static `domain_merge`, `domain_toDouble`; `interp1`, `polyfit`, `poly` on a Domain; deprecated linop methods `cumsum/diag/diff/eye/feval/fred/sum/volt/zeros(::Domain)`; deprecated `ode113/ode15s/ode45(odefun, ::Domain, ...)` |
| `quasimatrix.jl` | quasimatrix.m; `numel`; quasimatrix helpers `_quasimatrix_new(cols)` (0 cols -> `ChebFun()`, 1 -> the ChebFun, else `Quasimatrix`), `_quasimatrix_cols(F)`, `_quasimatrix_col(F, k)` |
| `queries.jl` | dimCheck numColumns length size isempty ishappy hscale vscale isequal isfinite isinf isnan isreal issing iszero isdelta isQuasi isPeriodicTech |
| `transpose.jl` | transpose, ctranspose (`adjoint`, `'`), permute |
| `columns.jl` | extractColumns assignColumns mat2cell num2cell cheb2cell cell2quasi (= `chebfun_cell2quasi`) cheb2quasi quasi2cheb repmat |
| `display.jl` | display/disp (`disp(f)`, `disp(io, f)`, `show(io, MIME"text/plain", f)`), dispData; one-line 2-arg `show` |
| `flip.jl` | fliplr flipud |
| `misc.jl` | jump removeDeltas dirac logical deriv why chebtune |
| `measure.jl` | measure (+ private sortAndMerge, iscont, contCheck) |
| `chebvar.jl` | chebvar: macro `@chebvar x y [a b]` and function `chebvar("x", "y", "[a b]")` |
| `isSubset.jl`, `explain.jl` | isSubset, explain |

All methods accept both `ChebFun` and `Quasimatrix` (`AbstractChebfun`)
where MATLAB loops over `numel(F)`; MATLAB `F(k)` on a chebfun array is
`_quasimatrix_col(F, k)`.

## Integration changes outside src/chebfun/struct

* `src/chebfun/include.jl`: added `"struct"` to the group loop (right after
  `"core"`, so later groups can use `Domain` in signatures).
* `src/chebfun/core.jl` (vertical slice): deleted the definitions of my
  methods: `isempty`, `numColumns`, `length`, `size` (2 methods), `hscale`,
  `vscale`, `ishappy`, `isreal`, and `Base.show(::IO, ::ChebFun)`.  main
  (with core, 734e3db) is merged into this branch; the core.jl conflict was
  resolved by leaving only a comment in core.jl.
* Requests of NOTES-chebfun-core.md addressed: transpose/adjoint of ChebFun
  and Quasimatrix; isempty/numColumns/hscale/vscale of Quasimatrix; issing,
  isdelta, isPeriodicTech, extractColumns (also with an empty index, as in
  `f(:, 2:end)`), num2cell, cheb2cell, cheb2quasi, quasi2cheb (exported),
  isequal, dirac, quasimatrix; `domain_merge(doms...)`; the hooks
  `_chebfun_isdomainobj(::Domain) = true`, `_chebfun_domaindouble(::Domain)`;
  `isempty` is true for a chebfun whose funs have 0 columns.  I do not define
  getindex/setindex!/call syntax/getproperty (core's).
* Exports (include_struct.jl): all MATLAB-public struct names, `@chebvar`,
  `Domain`, `domain_merge`, `domain_toDouble`, and `poly, polyfit, interp1,
  fred, volt` (the @domain methods; other groups own the @chebfun methods of
  these names).  This also exports the compat functions `numel`, `repmat`,
  `fliplr`, `flipud` (now with ChebFun methods).

## Tests

Ported: test/chebfun/test_{isempty,isequal,isfinite,isinf,isnan,iszero,
extractColumns,assignColumns,mat2cell,cell2quasi,repmat,permute,fliplr,
flipud,removeDeltas,logical,deriv,deltaOps,points}.jl,
test/misc/test_{isSubset,chebvar}.jl, test/domain/test_{merge,polyfit,poly}.jl
(+ test/domain/runtests.jl, test/chebfun/runtests.jl from the template).
Extra Julia tests (no MATLAB test file exists; values from MATLAB R2025a):
test/chebfun/test_{disp,dirac (+jump),measure,chebtune (+why)}.jl,
test/misc/test_{quasimatrix,explain}.jl.  MATLAB comparison cases:
tools/compare/cases_struct.jl (32 cases, all agree to 1e-13).

No test is marked `@test_broken`: the only failures in this worktree are
calls to arith/calculus methods that are not merged yet (they pass on a merge).

Results.  Column A: this worktree (main incl. core 734e3db; arith and
calculus not merged).  Column B: a temporary local merge of this branch with
the arith branch (worktree-agent-a0f4fd227989359f9) and the calculus branch
(worktree-agent-aec5a4be34156a71f), discarded afterwards.

| test file | A (pass/error) | B (pass) | errors in A caused by |
|-----------|----------------|----------|------------------------|
| chebfun/test_isempty | 8/1 | 13 | `abs` (arith) |
| chebfun/test_isequal | 12/0 | 12 | |
| chebfun/test_isfinite | 6/0 | 6 | |
| chebfun/test_isinf | 6/0 | 6 | |
| chebfun/test_isnan | 8/0 | 8 | |
| chebfun/test_iszero | 14/0 | 14 | |
| chebfun/test_extractColumns | 1/3 | 4 | `normest` (calculus) |
| chebfun/test_assignColumns | 13/2 | 30 | `abs` (arith), `norm` (calculus) |
| chebfun/test_mat2cell | 35/0 | 35 | |
| chebfun/test_cell2quasi | 1/0 | 1 | |
| chebfun/test_repmat | 2/0 | 2 | |
| chebfun/test_permute | 2/2 | 4 | `norm` (calculus) |
| chebfun/test_fliplr | 11/0 | 11 | |
| chebfun/test_flipud | 11/0 | 11 | |
| chebfun/test_removeDeltas | 0/1 | 3 | `roots` (calculus, via dirac) |
| chebfun/test_logical | 0/1 | 9 | `roots` (calculus, via addBreaksAtRoots) |
| chebfun/test_deriv | 6/1 | 8 | `sign` (arith) |
| chebfun/test_deltaOps | 0/1 | 6 | `roots` (calculus, via dirac) |
| chebfun/test_points | 2/0 | 2 | |
| misc/test_isSubset | 8/0 | 8 | |
| misc/test_chebvar | 0/2 | 5 | `power` (arith), `norm` (calculus) |
| domain/test_merge | 1/0 | 1 | |
| domain/test_polyfit | 8/0 | 8 | |
| domain/test_poly | 5/0 | 5 | |
| chebfun/test_measure (extra) | 3/3 | 6 | `power` (arith), `roots`/`norm` (calculus) |
| chebfun/test_dirac (extra, + jump) | 2/2 | 14 | `roots` (calculus), `sign` (arith) |
| chebfun/test_disp (extra) | 6/1 | 12 | `roots` (calculus, via dirac) |
| chebfun/test_chebtune (extra, + why) | 7/0 | 7 | |
| misc/test_quasimatrix (extra) | 10/2 | 40 | `abs` (arith) |
| misc/test_explain (extra) | 0/1 | 8 | `chebcoeffs` (calculus) |
| **total** | | **299/299** | |

Also on merge B, the core tests that call struct methods pass: test_get (38),
test_subsref (24; needed the empty-column-index fix in extractColumns),
test_trigcasting (22), test_horzcat, test_vertcat, test_restrict,
test_defineInterval, test_definePoint, test_end, test_feval, test_overlap,
test_changeTech, test_join, test_merge, test_constructor_{basic,singfun,
unbndfun} (306 checks, 0 failures).  `Test.detect_ambiguities(Chebfun)`
reports no ambiguity involving struct files.

## Methods needed from other groups (called with MATLAB signatures)

* core (all present on main 734e3db): `chebfun(...)` (array of Funs, numeric 1xm matrix = constant
  array-valued, "coeffs", "tech", "chebkind", "exps", splitting, cell
  `Any[...]` ops), `domainCheck(f, g)` (also with a numeric first argument,
  as in cell2quasi), `domain(f, "ends")`, `overlap(f, g)`, `Base.hcat` /
  `Base.vcat` of ChebFuns (`[f g]`; also 1 argument, empties, quasimatrix
  formation), `restrict(F::Quasimatrix, dom)`, `get(F, "domain" | "deltas" |
  "points")`, `feval(f, x, "left"/"right")`, `feval(::Quasimatrix, x)`,
  subsref `f(:, idx)` (tests only), `addBreaksAtRoots`,
  `chebfun_getValuesAtBreakpoints(funs, ends)`.
* arith: `conj` (adjoint), `plus/minus/times` incl. scalars, `sign`, `abs`,
  `heaviside`, `minimum(f)/maximum(f)` (measure), `power` (tests).
* calculus: `roots(f, "nojump", "nozerofun")`, `roots(f)`, `diff(f, n)`,
  `chebcoeffs`, `sum`, `norm`, `normest`, `innerProduct`, `cumsum` (tests).
* linalg: `chebfun_interp1(x, y, method, dom)` (DOMAIN/INTERP1).
* ode: `chebfun_ode113`, `chebfun_ode15s`, `chebfun_ode45` (deprecated
  DOMAIN/ODE* wrappers).
* plotting: `scribble(s)` (`why(f, n; nargout=1)`).
* chebop round: `linop`, `operatorBlock_{cumsum,mult,diff,eye,fred,volt,zeros}`,
  `functionalBlock_{feval,sum}` for the deprecated @domain operator methods
  (names guessed from DESIGN 2; adapt when the chebop stack is ported).

## Issues found in other groups' code (on a temporary local merge)

* core, `cat` ambiguity: `cat(dim::Integer, f::Union{ChebFun,Quasimatrix},
  varargin...)` (core/cat.jl:180) and `cat(dim::Integer, a,
  f::Union{ChebFun,Quasimatrix}, varargin...)` (core/cat.jl:181) are ambiguous
  for `cat(2, chebfun(sin), chebfun(cos))` -> MethodError (still on main
  734e3db).  quasi2cheb therefore calls `hcat`/`vcat` directly.  Fix: add a
  method `cat(::Integer, ::Union{ChebFun,Quasimatrix},
  ::Union{ChebFun,Quasimatrix}, ::Vararg)` or restrict the second signature.
* core (splitting constructor), lengths differ from MATLAB:
  `chebfun(x -> [sin(x), abs(x)], "splitting", "on")` has piece lengths
  [12, 12], MATLAB [13, 13] (same domain [-1, 1.155282253427895e-17, 1]);
  hence vscale is 0.9999999999999996 (MATLAB 1).
* core/classicfun (noise level): `chebfun(x -> abs(x - 0.1), "splitting",
  "on")`: f.funs[2] (domain [0.09999999999999999, 1] as in MATLAB) has coeffs
  [0.45, 0.45000000000000007], MATLAB [0.45000000000000007,
  0.45000000000000007]; lval is -5.6e-17 instead of 0 (visible in disp).
  Similarly `chebfun(x -> [sin(x), cos(x)], [-1, 0, 1])` shows rval
  4.6e-18 for the first piece where MATLAB shows -5.9e-17.
* Not bugs (rounding amplification): `deriv(u, x, 2)` = `diff(u, 2)` agrees
  with MATLAB to only 1.2e-13 relative for `u = sin(exp(x))` on [0, 2]
  (u's coefficients agree to 1.7e-16; differentiation amplifies by ~n^2).
  explain's plateauPoint/j2 for noise-level coefficient tails (see below).

## Deviations from MATLAB (and why)

* Display: MATLAB `format compact` layout (no extra blank lines); the REPL
  display (`show(io, MIME"text/plain", f)`) is the DISP text without the
  final newline (MATLAB's "f =" header uses `inputname`).  The 2-argument
  `show(io, f)` (used inside arrays) is a one-line summary (no MATLAB analog).
  The strings match MATLAB R2025a's `disp` exactly (test_disp.jl).
* `vscale(empty)` returns `Float64[]` (MATLAB `[]`).  `vscale` reads the FUN
  vscales directly (`get(fun, :vscale)`) instead of `get(F, 'vscale-local')`
  (identical values, no dependency on core's `get`).
* `isnan(F)`: MATLAB passes the whole array to `columnIsnan` (an error for a
  quasimatrix); we test each column.  `isfinite(F)` keeps MATLAB's
  `any(...)` over columns (true if any column is finite).
* `ishappy(empty)` returns true (MATLAB: unassigned output error).
* `length(F; nargout=2)`, `quasi2cheb(F; nargout=2)` for the second outputs.
* `size(f)` returns a tuple `(Inf, m)` / `(m, Inf)`; empty: `(Inf, 0)` as in
  MATLAB (the slice returned `(0, 0)`).
* Cells returned by mat2cell/num2cell/cheb2cell are matrices (1xK for column,
  Kx1 for row CHEBFUNs) with the narrowest eltype; cell inputs (cell2quasi,
  quasimatrix) may be vectors, matrices or tuples (`Any[f, 2]`).
* `quasi2cheb` calls `hcat`/`vcat` instead of `cat(2 - isTransposed, ...)`
  (same thing in MATLAB; avoids the core `cat` ambiguity below).
* `permute(f, order)`: MATLAB validates ORDER with `permute(eye(2), order)`;
  we check the same rule (a permutation of 1:n, n >= 2) directly.
* `measure`: MATLAB uses the obsolete `f.ends` for `a = -Inf, b = Inf`
  (would error); we use `f.domain`.  `get(f, 'deltas')` is only called when
  `isdelta(f)` (MATLAB's result is empty otherwise); same in `disp`.
* `removeDeltas`: passes `F.domain` to `chebfun_getValuesAtBreakpoints`
  (unused without an op; MATLAB passes only the funs).
* `deriv(empty, x)` returns `Float64[]` (MATLAB: unassigned output).
* `chebvar`: MATLAB's command syntax assigns in the caller workspace; Julia
  has the macro `@chebvar x y [0 1]` plus a function form returning the
  CHEBFUNs.  String domains are parsed for numbers, `pi`, `inf`.
* `why(f, r; nargout=1)` returns `scribble(s)`; non-ASCII strings are always
  used (MATLAB's pre-7.9 fallback dropped).
* `chebtune`: no audio playback in Julia; the samples are computed exactly as
  in MATLAB and returned with `nargout >= 1`; MATLAB's non-Java warning
  `CHEBFUN:CHEBFUN:chebtune:unsupportedPlatform` is always issued.
* `explain(ff, epsval)`: `ff` must be a function (no strings); instead of
  plotting it returns an MStruct with the plot data (f, g, gc, fc,
  plateauPoint, envelope, j2, ruler).  MATLAB's axis-dependent replacement of
  zero envelope entries is omitted.  The modified standardChop reproduces
  MATLAB's (cutoff, plateauPoint, j2) exactly on identical coefficients;
  plateauPoint/j2 of the full explain may differ for noise-level tails
  (e.g. Runge: 179/230 vs MATLAB 177/228; cutoff 189 agrees) because the
  coefficient tails differ at rounding level.
* @domain: `Domain` is an `AbstractVector{Float64}` (MATLAB: subclass of
  double); `domain.merge` -> `domain_merge`, `domain.toDouble` ->
  `domain_toDouble`.  `validate(dom; nargout=0)` throws.
* Test ports: MATLAB `sin(Inf) = NaN` but Julia throws, so test ops on
  `[0, Inf]` use `isfinite(x) ? sin(10x) : NaN`; MATLAB `f(:, idx)` is
  written `f(:, idx)` (core's subsref), `xx(:,2) = []` is
  `assignColumns(xx, 2, [])`, cell ops are `Any[...]`, `f.points` is
  `get(f, "points")`, MATLAB `A = []` before `[A dirac(...)]` is `chebfun()`.
  test_isequal keeps the two checks that MATLAB overwrote (pass(7), pass(8)).
