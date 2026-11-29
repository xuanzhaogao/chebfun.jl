# NOTES: chebfun group "linalg" (Round 2)

## What is ported

Source in `src/chebfun/linalg/`, included from `src/chebfun/include_linalg.jl`
(which also includes `src/compat/extra_chebfun_linalg.jl`).

| MATLAB file | Julia | file |
|---|---|---|
| @chebfun/qr.m | `qr(A, econ=nothing; nargout=1)` -> `Q` or `(Q, R)` (R always a Matrix, 1x1 for one column; same nargout convention as chebtech/bndfun qr) | linalg/qr.jl |
| (abstractQR.m, quasimatrix case) | `abstractQR(A::Quasimatrix, E::Quasimatrix, ip, norm, tol)` (new method; numeric method stays in toplevel) | linalg/qr.jl |
| @chebfun/svd.m | `svd(A, econ=nothing; nargout=3)` -> `(U, S, V)`; `svdvals(A)` = `svd(A; nargout=1)` (MATLAB `s = svd(A)`) | linalg/svd.jl |
| null.m, orth.m | `null(A)`, `orth(A)` (new exported names) | linalg/svd.jl |
| pinv.m, rank.m, cond.m | `pinv(A, tol=nothing)`, `rank(A, tol=nothing)`, `cond(A)` (extend LinearAlgebra) | linalg/svd.jl |
| subspace.m | `subspace(A, B)` | linalg/svd.jl |
| lu.m | `L, U, p = lu(A)` (always the 3-tuple) | linalg/lu.jl |
| inv.m | `inv(f::ChebFun, [pref], "algorithm", ..., "eps", ..., "splitting", ..., "monocheck", ..., "rangecheck", ...)` (inverse function; all six algorithms) | linalg/inv.jl |
| mldivide.m, mrdivide.m | `mldivide(A, B)`, `mrdivide(B, A[, "ls"])`; operators `A \ B`, `B / A` whenever a ChebFun/Quasimatrix is involved | linalg/mldivide.jl |
| gmres.m | `gmres(L, f, restart=Inf, tol=1e-10, maxit=36, M1inv=nothing, M2inv=nothing; nargout=1)` | linalg/gmres.jl |
| interp1.m, spline.m, pchip.m, lagrange.m (static) | `chebfun_interp1`, `chebfun_spline`, `chebfun_pchip`, `chebfun_lagrange` | linalg/interp1.jl |
| vander.m | `vander(f, n)` | linalg/vander.jl |
| randnfun.m, smoothie.m (top-level) | `randnfun(...)`, `smoothie(...)` | linalg/randnfun.jl |
| gpr.m (top-level) | `gpr(x, y, opts...; nargout=1)` -> `f`, `(f, fvar)`, `(f, fvar, samples)` | linalg/gpr.jl |
| conformal.m, conformal2.m (top-level) | `f, finv, pol, polinv = conformal(C, ...)`, `f, finv, rho, pol, polinv = conformal2(C1, C2, ...)` | linalg/conformal.jl |
| expm.m, eigs.m | nothing to port: the @chebfun files are 2-line help stubs ("See chebop/expm"); the real code is in @chebop/@linop (chebop round). No MATLAB tests. | -- |

MATLAB built-ins used by these files on numeric data and missing in Julia are
in `src/compat/extra_chebfun_linalg.jl`: `_mspline` (spline), `_mpchip`
(pchip), `_minterp1linear` (interp1 'linear'), `_minpolygon` (inpolygon).
Following the new DESIGN rule they are implemented from the published
algorithms (de Boor not-a-knot slope equations; Fritsch-Carlson/Butland
slopes; cubic Hermite form; crossing-number test), not from MathWorks
sources, and agree with MATLAB's spline/pchip outputs to <= 1.4e-15
(relative, 253 values incl. not-a-knot, clamped, n = 2, 3, vector-valued).
Private helpers: `_linalg_*` (linalg/common.jl), `_<file>_*`.

Exports (include_linalg.jl): qr, svd, svdvals, null, orth, pinv, rank, cond,
lu, inv, subspace, mldivide, mrdivide, gmres, vander, chebfun_interp1,
chebfun_spline, chebfun_pchip, chebfun_lagrange, randnfun, smoothie, gpr,
conformal, conformal2.

`tools/compare/cases_linalg.jl`: MATLAB comparison cases (qr R/Q, svd, rank,
cond, pinv, null, lu, mldivide, mrdivide 'ls', inv, interp1 poly/linear/trig,
spline, pchip, lagrange, vander, subspace, gmres, gpr, conformal2).

## Tests

Ported (same tolerances): test/chebfun/test_{qr,svd,null,orth,pinv,subspace,
chebfun_lu,mldivide,mrdivide,gmres,inv,interp1,spline,pchip,kronOp}.jl and
test/misc/test_{randnfun,smoothie,gpr,conformal,conformal2}.jl.
`test/chebfun/runtests.jl` created (copy of the chebtech template).

### Results

Almost every test needs methods of the struct, arith and calculus groups
(extractColumns, cheb2quasi, quasi2cheb, transpose/adjoint, mtimes with
matrices, innerProduct, norm, normest, roots, std, cov, ...).  In this
worktree (main incl. the merged core group, without struct/arith/calculus)
they therefore error.  To test my code I assembled a **trial integration**
(scratch copy: this worktree + the current src/chebfun/{core,struct,arith,
calculus,approx} of the other groups' worktrees, 2026-11-29 ~04:00) with two
local, uncommitted workarounds for other groups' bugs (see "Issues" 1, 2).
Results there:

| test file | result |
|---|---|
| chebfun/test_qr | 15/15 pass |
| chebfun/test_svd | 9/9 pass |
| chebfun/test_null | 5/5 pass |
| chebfun/test_orth | 5/5 pass |
| chebfun/test_pinv | 5/5 pass |
| chebfun/test_subspace | 6/6 pass |
| chebfun/test_chebfun_lu | 8/8 pass |
| chebfun/test_mldivide | 9/9 pass (incl. the SINGFUN cases) |
| chebfun/test_mrdivide | 10/10 pass (incl. SINGFUN and UNBNDFUN cases) |
| chebfun/test_gmres | 2/2 pass |
| chebfun/test_inv | 33/33 pass (all six algorithms) |
| chebfun/test_interp1 | 35/35 pass |
| chebfun/test_spline | 14/14 pass |
| chebfun/test_pchip | 12/12 pass |
| chebfun/test_kronOp | 3/3 pass (kron error identifiers), 10 broken: tests 1-10 need chebop (kron(f, g', 'op') -> OPERATORBLOCK, chebmatrix, matrix, cheboppref, chebcolloc1/2, trigcolloc) |
| misc/test_randnfun | 23/23 pass |
| misc/test_smoothie | 7/7 pass |
| misc/test_gpr | 21/21 pass |
| misc/test_conformal | 4/4 pass |
| misc/test_conformal2 | 1/1 pass |

Total 237 pass, 10 broken (needs chebop), 0 fail.  Because they pass with the
other groups' code, I kept these as `@test` (marking them `@test_broken`
"needs <group>" would turn all of them into "Unexpected Pass" errors at the
merge); they error in this worktree alone only because struct/arith/calculus
are not merged yet.

MATLAB comparison (`tools/compare/cases_linalg.jl`, trial integration): 27/27
cases agree with MATLAB to <= 1.24e-15 relative (tol 1e-13).

Test changes w.r.t. MATLAB (no tolerance changed):
* test_interp1: the two `x = rand(11,1)` draws are MATLAB's draws after
  `seedRNG(6178)` (hard-coded).  Test 25 (polynomial interpolation through 11
  random points, tol 100 eps) depends on the conditioning of the point set:
  MATLAB itself gives 1.6e-14 with its own draws but 1.4e-11 with Julia's;
  with MATLAB's points Julia gives 1.4e-14.
* test_gmres: `exp(1i.*w.*x)` is written `exp.((1im * w) .* x)` (see Issue 3).
* test_svd: MATLAB's catch block assigns pass(7) (bug); ported as the error
  identifier check.  test_qr: the duplicated CHEBTECH1 block is ported once.

## Methods used from other groups (call sites use MATLAB signatures)

* core: `chebfun(...)` (cell-of-funs, "chebkind", "trig", "coeffs", "eps",
  "splitting", "noVectorCheck", pref), `feval`/call syntax (incl. `f(x, k)`,
  `f(x, "left")`), `getindex` (`A[:, k]`), `setindex!` (`A[0.5, :] = v`),
  `horzcat`/`hcat`, `restrict`, `simplify`, `newDomain`, `domainCheck`,
  `tweakDomain`, `chebfun_tolUnion`, `domain`.
* struct: `numColumns`, `size`, `length`, `vscale`, `isempty`,
  `extractColumns`, `assignColumns`, `cheb2quasi`, `quasi2cheb(F; nargout=2)`,
  `transpose`, `adjoint`, `fliplr`, `quasimatrix`.
* arith: `plus`, `minus`, `times`, `mtimes` (with matrices on either side,
  row*column), `rdivide`, `minandmax` -> `(vals, pos)`, `findmax`, `abs`,
  `angle`, `unwrap`, `sign`, `exp`, `sin`, `real`, `imag`, `conj`, `power`,
  `max(0, f)`.
* calculus: `innerProduct`, `norm` (2, Inf), `normest`, `sum` (incl.
  `sum(f, 2)`), `cumsum`, `diff`, `roots`, `mean`, `std`, `cov`, `kron`,
  `trigcoeffs`, `arcLength`, `chebpoly`, `legpoly` (incl. `legpoly(n, dom,
  "norm", 1)` for the quasimatrix QR).
* approx: `aaa(F, Z, "tol", tol; nargout = 2)`.
* toplevel: `baryWeights`, `bary`, `trigBary`, `trigpts`, `chebpts`,
  `VAorthog`, `abstractQR` (numeric).

`/` and `\` with a ChebFun/Quasimatrix operand are defined here (MATLAB
mrdivide/mldivide; `B / A` without a flag is `rdivide`).  The vertical-slice
`/(f::ChebFun, c::Number)` in src/chebfun/arith.jl must disappear with the
arith group's rewrite (their worktree already removed it); no ambiguities
(`Test.detect_ambiguities` reports none involving linalg methods).

## Issues found in other components (not fixed here)

1. core (merged on main): `cat(2, f::ChebFun, g::ChebFun, ...)` is ambiguous
   between `Base.cat(dim::Integer, f::Union{ChebFun,Quasimatrix}, varargin...)`
   and `Base.cat(dim::Integer, a, f::Union{ChebFun,Quasimatrix}, varargin...)`
   (src/chebfun/core/cat.jl:180-181).  Hit by struct's `quasi2cheb` (used by
   qr/svd of quasimatrices).  Fix: add
   `Base.cat(dim::Integer, f::Union{ChebFun,Quasimatrix}, g::Union{ChebFun,Quasimatrix}, varargin...)`.
2. arith (worktree a0f4fd...): `if iszero(y.funs[k])` in
   src/chebfun/arith/complex.jl:132 (`_atan2_columnAtan`, used by `angle`):
   `iszero` of a fun returns a 1 x m Bool matrix -> "non-boolean used in
   boolean context" for complex trig chebfuns (conformal).  Use
   `mtrue(iszero(...))` (they already fixed the same pattern in rdivide.jl).
3. compat/broadcast.jl: a nested scalar broadcast inside a Chebfun broadcast
   (`1im .* w .* x` with numbers `1im`, `w` and a ChebFun `x`) passes a lazy
   `Broadcasted` object to `times` (MethodError).  The ChebStyle `broadcasted`
   should materialize non-Chebfun `Broadcasted` arguments.
4. arith: `abs(diff(C))` for the complex periodic C of test_conformal gives
   length 80 where MATLAB gives 78 (values agree).
5. Lower layers: `feval` of `sin(chebfun(x -> x))` differs from MATLAB in the
   last bit at ~60% of points; consequently `inv` (sampled with tol = eps and
   sampleTest off) gives lengths that differ from MATLAB by +-2 out of ~50
   (e.g. brent 52 vs 50, roots 50 vs 48), while values agree to 2e-16 and the
   bisection iterates agree bitwise wherever the fevals do.
6. toplevel `baryWeights`: differs from MATLAB by ~1e-15 relative; only
   visible for ill-conditioned point sets (see test_interp1 above).
7. approx `aaa`: in conformal, the AAA fits of the (MATLAB-identical, 1e-15)
   boundary data give 4 poles instead of MATLAB's 3 and report ~90 Froissart
   doublets where MATLAB reports none; the conformal tests still pass.
   (MATLAB's conformal/conformal2 switch off 'CHEBFUN:aaa:Froissart' while
   aaa.m warns with id 'AAA:Froissart'; kept as in MATLAB.)

## Deviations from MATLAB (and why)

* nargout conventions (DESIGN 6): `qr(...; nargout=1)` returns `Q`
  (as the chebtech/bndfun qr); `svd` returns `(U, S, V)` by default and
  `svdvals`/`nargout=1` the singular values; `lu` always returns
  `(L, U, p)`; `gpr` uses `nargout` (1: f, 2: (f, fvar), 3: + samples);
  `conformal`/`conformal2` always return the full tuple.  `R` from qr is
  always a Matrix (1 x 1 for one column).
* `vscale(A)` is reduced with `maximum` (`_linalg_vscale`) so that the code
  works whether vscale returns a scalar (MATLAB, struct group) or a row.
* gmres: `[]`/`nothing` for restart/tol/maxit means the default (MATLAB's
  `[]` restart would break the loop); `flag` is 0 if no iteration is needed
  (MATLAB leaves it unassigned).
* conformal/conformal2: the 'plots' option is accepted and ignored (plotting
  component); `tic/toc` -> `time()`.
* MATLAB built-ins spline/pchip/interp1('linear')/inpolygon:
  re-implemented from published algorithms (see above), not ported.
* Kept as in MATLAB (bugs or oddities): `inv`'s fInverseRoots indexes the
  roots with an index into the domain when there is not exactly one root;
  the Illinois method's `side(I1) == -1` masks index the first nnz(I1)
  entries; `gpr` without data and with samples uses the non-existent field
  `opts.sigmaf` (errors, as in MATLAB); `gpr`'s mean uses `sigmaY` (not
  `sigmaY^2`) on the diagonal.
* expm.m and eigs.m of @chebfun are help-only stubs; nothing to port here.
