# NOTES: ballfun component

Port of @ballfun (66 files) and @ballfunv (34 files) to `src/ballfun/`, with
the tests of tests/ballfun (49 files) -> test/ballfun and tests/ballfunv (25
files) -> test/ballfunv.  Every MATLAB file has a Julia counterpart (the
graphics files as plot-data functions).

## Files

| file | contents |
|------|----------|
| types.jl | `BallFun` (coeffs::NumArr3 = m x n x p Float64/ComplexF64 array, isReal::Bool, domain), `BallFunv` (comp::Vector{BallFun}); field normalisation (`f.coeffs = ...` narrows complex data with zero imaginary part, as MATLAB arithmetic does) |
| transforms.jl | `coeffs2vals(BallFun, X)`, `vals2coeffs(BallFun, X)` (static methods ballfun.coeffs2vals/vals2coeffs), `coeffs3`, `simplify`, the shared happiness check (`_ballfun_happiness`, chebtech2/trigtech happinessCheck on the max-abs coefficient profiles); FFTs of 3D arrays along a dimension through `mfft`/`mifft` |
| constructor.jl | `ballfun(...)` = @ballfun/ballfun.m + constructor.m: function of (x,y,z) (default) or (r,lambda,theta) ("spherical"/"polar"), numeric values (doubled up, BMC-III imposed), "coeffs", fixed size [m,n,p], "vectorize", "eps", pref, strings (str2op); private evaluate, ImposeBMC, fixTheSize, parseInputs, vectorCheck, ballfunHappiness |
| feval.jl | feval (Cartesian, spherical; scalars, ndgrid fast paths of all 6 orderings, general arrays), fevalm (Clenshaw in r, Horner in lambda and theta), call syntax / subsref (`f(x,y,z)`, `f(r,l,t,"spherical")`, `f(c,:,:)` etc. -> DISKFUN slices, `f(r,:,:,"spherical")` -> SPHEREFUN, `f(:,:,:)`, "{}" error), get, size, isempty, vscale, sample, show/disp |
| arith.jl | plus, minus, uminus, uplus, times, mtimes, mrdivide (+ rdivide for scalars), power, compose, abs, conj, real, imag, cos, cosh, exp, log, sin, sinh, sqrt, tan, tanh, isequal, iszero, vertcat (`[f; g; h]` -> BALLFUNV); eager-broadcasting hooks |
| calculus.jl | diff (Cartesian x/y/z and intrinsic r/lambda/theta derivatives, order k), gradient, grad, laplacian, lap, sum (dim 1 -> SPHEREFUN, 2/3 -> DISKFUN), sum2 (-> CHEBFUN), sum3, integral, mean, mean2, mean3, norm |
| helmholtz.jl | helmholtz (Dirichlet and Neumann, K = 0 Legendre path for the zeroth Neumann mode), poisson; ComputeBoundary (function of (lambda,theta) or (x,y,z), SPHEREFUN, or coefficient matrix) |
| misc.jl | `ballfun_solharm` (static ballfun.solharm, real and "complex"), rotate (+ the NUFFT-based fastSphereEval, besselCoeffs, chebT), diskfun (slices), spherefun (restriction to a sphere), projectOntoBMCIII, scan (error) |
| ballfunv.jl | `ballfunv(...)`, isempty, size (3 x 3), get, iszero, isequal, feval, fevalm, call syntax / subsref, plus, minus, uminus, uplus, times, mtimes, mrdivide, power, conj, real, imag, norm, cross, dot, curl, divergence/div, laplacian, show/disp |
| ptdecomposition.jl | `ballfunv_PT2ballfunv` (static ballfunv.PT2ballfunv, with rcurl), PTdecomposition (with PTequation), HelmholtzDecomposition (two- and three-component forms, ComputeNormalBoundary) |
| plotdata.jl | plot DATA only (no graphics): `plotData(f)` / `plotData(f, "WedgeAz")` / `plotData(f, "WedgePol")` and `surfData` (plot.m, surf.m), `sliceData` (slice.m), `plotcoeffsData` (plotcoeffs.m), `quiverData` / `quiver3Data` (ballfunv quiver.m, quiver3.m) |

Names: static methods `coeffs2vals(BallFun, X)`, `vals2coeffs(BallFun, X)`,
`ballfun_solharm(l, m[, "complex"])`, `ballfunv_PT2ballfunv(P, T)`.
Private helpers are prefixed `_ballfun_`.

## Agreement with MATLAB

tools/compare/cases_ballfun.jl (38 cases: constructor lengths in r, lambda,
theta for Cartesian/spherical/complex/values/coeffs inputs, coefficients,
norm, sum3, sum2 (all three pairs), feval/fevalm, vscale, sample, plus,
times, compose, power, diff (x, y, z, r), laplacian, solharm, rotate,
ballfunv curl/div, PT2ballfunv, PTdecomposition):

* default FFTW (FFTW.jl 3.3.11): 36/38 within 1e-13; one constructor length
  differs (`sin(x.*y.*z)`: theta length 55 vs 51) -- a chopping decision on
  roundoff noise of the FFTs;
* with `CHEBFUN_FFTW_LIBRARY` = MATLAB's libmwfftw3 (FFTW 3.3.8): 38/38;
  `vals2coeffs(BallFun, X)` is then bit-identical to MATLAB's
  `ballfun.vals2coeffs` (checked on a 27 x 42 x 42 array) and all lengths
  agree.

Two cases were changed to compare values only, since their lengths are
chopping decisions on roundoff noise:
`ballfun(@(x,y,z) x.^2.*cos(y)-1)` has theta length 41 in MATLAB and 29 here
even with MATLAB's FFTW (the sampled values differ in the last bit in 1.5% of
the points because MATLAB's sin/cos are not reproducible, DESIGN 5.28; with
MATLAB's own coefficients the ported happiness check gives MATLAB's 41), and
the toroidal scalar T of PTdecomposition (theta length 13 vs 7; the values
agree to 1e-16).

helmholtz (checked against MATLAB with a local port of
chebop2.bartelsStewart): Dirichlet K = 0 and K = 2, Neumann K = 0 (with the
Legendre zero mode) and K = 2 give identical sizes and values to 1e-14.

## Tests

`julia --project=. test/ballfun/runtests.jl`, `test/ballfunv/runtests.jl`
(fresh process, no shims): see the counts at the end of this file.  With
local test shims for the missing chebop2 function (not committed) all 37
solver checks marked broken pass (they show up as "Unexpected Pass"), i.e.
all ported checks pass except those needing spherefun/diskfun.

Broken checks (causes outside this component):

* needs chebop2: `chebop2_bartelsStewart` (the Sylvester solver of
  helmholtz): test_helmholtz 32 (all examples except the two Neumann K = 0
  problems whose only lambda mode is the zeroth one), test_poisson 1,
  ballfunv/test_HelmholtzDecomposition 4.  The calls are inside the
  `@test_broken` expressions; they pass with the chebop2 port in worktree
  agent-ade78fc52b6f30a36 (same signature, `chebop2_bartelsStewart(A, B, C,
  D, E, xsplit, ysplit)`).
* needs spherefun: `spherefun` (constructor), `spherefun_coeffs2spherefun`,
  `coeffs2(::SphereFun, n, p)`, `spherefun_sphharm`, `spherefunv_unormal`,
  `[s1; s2; s3]` of SPHEREFUNs (-> SPHEREFUNV), minus/norm/dot/sum2 of
  SPHEREFUN(V): test_feval 2, test_spherefun 3, test_sum 2, test_mean 1,
  test_solharm 1, test_helmholtz 4 (SPHEREFUN boundary data),
  ballfunv/test_divergence 1.
* needs diskfun: `diskfun` (constructor from a function, from "polar" data
  and from a matrix of values), `diskfun_coeffs2diskfun`, minus/norm:
  test_diskfun 6, test_sum 2, test_mean 2.

The sibling worktrees use exactly these names (spherefun
agent-acd213b4d01bba7a6, diskfun agent-aa52474c93cd114ef).  The BALLFUN
methods `spherefun(f::BallFun, r = 1)` and `diskfun(f::BallFun, ...)` are
methods of their constructors (MATLAB @ballfun/spherefun.m, diskfun.m).

## Requests for the integrator (src/compat/fft.jl)

* `mifft` of a matrix assembles the columns with
  `reduce(hcat, res; init = ...)`, which copies the growing matrix for every
  column (quadratic: 12 GB of allocations for one 42 x 82 x 74 transform).
  ballfun works around it with a column loop into a preallocated matrix
  (`_ballfun_mifftcols`, same results); a fix in compat (preallocate, as
  `mfft` does) would help every component.
* Every column transform creates a new FFTW plan; for BALLFUN arrays
  (thousands of short columns) planning dominates (about 1 s for a
  42 x 82 x 74 coeffs2vals).  Caching plans per (length, kind, alignment)
  in `_fft_c2c/_fft_r2c/_fft_c2r` would make the ballfun tests several times
  faster without changing any result.

## Deviations / notes

* Function handles: a Julia function is evaluated pointwise (the MATLAB
  'vectorize' loop); a `VecOp` is called on the whole 3D ndgrid arrays.
  "vectorize" is accepted.  Cartesian ops are composed with
  x = r*sin(th)*cos(lam), y = r*sin(th)*sin(lam), z = r*cos(th) in MATLAB's
  operation order.  `vectorCheck` errors on Inf/NaN at the 8 test points as
  in MATLAB (and, as in MATLAB, `ballfun(g)` with a BALLFUN g and no
  "vectorize" warns that the vectorize flag is turned on, because the
  Cartesian test points lie outside the ball).
* compose/elementary functions use the MATLAB-exact helpers (`mexp`,
  `mlog`, `msqrt`, `mtan`, `msinh`, `mcosh`, `mtanh`, `mpower`); `cos`,
  `sin`, `abs`, `conj`, `real`, `imag` use Julia's.
* `size(f)` returns a tuple `(m, n, p)` (`()` for the empty BALLFUN);
  `size(v::BallFunv)` returns the 3 x 3 matrix of MATLAB.
* `feval` with scalars returns a number; with arrays an array of the shape
  of the first coordinate array.  `fevalm` returns length(r) x
  length(lam) x length(th).  `feval(v::BallFunv, ...)` concatenates the
  component values along dimension 2, as MATLAB's `[V1, V2, V3]`.
* `PTdecomposition(v)` returns the tuple `(P, T)` (MATLAB returns the array
  `[P, T]` for one output); `HelmholtzDecomposition(v; nargout = 3 | 4)`;
  `ballfunv_PT2ballfunv(P, T; nargout = 1 | 2)`.
* `times(f, c)` / `f .* c` with a scalar c is accepted (= `mtimes`;
  MATLAB's times errors on the size sum).
* MATLAB `cart2sph` (a MATLAB built-in) is implemented from its documented
  formulas with hypot (`_ballfun_cart2sph`).
* rotate/besselCoeffs: MATLAB evaluates besselj of half-integer orders at a
  negative argument (complex) and then zeroes those entries; the port only
  evaluates the integer-order entries (same matrix).  The `chebT(n)` quirks
  for n = 0, 1 are kept.
* projectOntoBMCIII: MATLAB's `A \ b` with an underdetermined A gives the
  basic (pivoted-QR) solution, which differs from Julia's minimum-norm
  solution for the 1 x m system; `_ballfun_basicsolve` reproduces MATLAB's
  basic solution for these special matrices.  (projectOntoBMCIII has no
  MATLAB test and no callers.)
* Plot functions return data (MStructs of surfaces x, y, z, C); `plotData`
  computes the slices of plot.m directly on the grid planes (MATLAB's
  `slice` interpolates at grid planes, i.e. returns the grid values).
* Test ports: test_feval pass(10) in MATLAB is `abs(f(0,0,0)-1i)` (true when
  nonzero); ported as the intended `abs(f(0,0,0) - 1im) < tol`.
  test_ballfun examples 11/12 (MATLAB `@(x,y,z) x*y` with 'vectorize') use
  plain Julia functions with "vectorize".  ballfunv/test_times keeps all
  five checks (MATLAB overwrites pass(3)/pass(4)).  test_helmholtz builds
  the Neumann data `sum(bc.coeffs, 1)` with `sum(...; dims = 1)`.
