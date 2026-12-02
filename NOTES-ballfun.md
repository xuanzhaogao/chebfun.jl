# BallFun and BallFunv port

The port covers all 66 files in MATLAB `@ballfun`, all 34 in `@ballfunv`, and
all 49 and 25 upstream test files, respectively. The Julia test runners
include the upstream ports plus regression tests for plotting and
`BallFunv` indexing. The upstream numerical tolerances are retained.

## Class inventory

Each name in the tables denotes one MATLAB `.m` file. Julia groups related
methods under `src/ballfun/`.

| `@ballfun` files | Julia file |
|---|---|
| `ballfun`, `constructor` | `types.jl`, `constructor.jl` |
| `coeffs2vals`, `coeffs3`, `simplify`, `vals2coeffs` | `transforms.jl` |
| `disp`, `display`, `feval`, `fevalm`, `get`, `isempty`, `sample`, `size`, `subsref`, `vscale` | `feval.jl` |
| `abs`, `compose`, `conj`, `cos`, `cosh`, `exp`, `imag`, `isequal`, `iszero`, `log`, `minus`, `mrdivide`, `mtimes`, `plus`, `power`, `real`, `sin`, `sinh`, `sqrt`, `tan`, `tanh`, `times`, `uminus`, `uplus`, `vertcat` | `arith.jl` |
| `diff`, `grad`, `gradient`, `integral`, `lap`, `laplacian`, `mean`, `mean2`, `mean3`, `norm`, `sum`, `sum2`, `sum3` | `calculus.jl` |
| `helmholtz`, `poisson` | `helmholtz.jl` |
| `diskfun`, `projectOntoBMCIII`, `rotate`, `scan`, `solharm`, `spherefun` | `misc.jl` |
| `plot`, `plotcoeffs`, `slice`, `surf` | `plotdata.jl`, `plotting.jl` |

| `@ballfunv` files | Julia file |
|---|---|
| `ballfunv`, `conj`, `cross`, `curl`, `disp`, `display`, `div`, `divergence`, `dot`, `feval`, `fevalm`, `get`, `imag`, `isempty`, `isequal`, `iszero`, `laplacian`, `minus`, `mrdivide`, `mtimes`, `norm`, `plus`, `power`, `real`, `size`, `subsref`, `times`, `uminus`, `uplus` | `types.jl`, `ballfunv.jl` |
| `HelmholtzDecomposition`, `PT2ballfunv`, `PTdecomposition` | `ptdecomposition.jl` |
| `quiver`, `quiver3` | `plotdata.jl`, `plotting.jl` |

## Test inventory

Each upstream `test_<name>.m` maps to `test/<class>/test_<name>.jl`.

`ballfun`:

```text
abs ballfun coeffs2vals coeffs3 conj constructor cos cosh diff diskfun exp
feval gradient helmholtz imag isempty isequal iszero laplacian log mean
mean2 mean3 minus mrdivide mtimes norm plus poisson power real rotate
sample sin sinh size solharm spherefun sqrt sum sum2 sum3 tan tanh times
uminus uplus vals2coeffs vscale
```

`ballfunv`:

```text
HelmholtzDecomposition PTdecomposition conj constructor cross curl divergence
dot feval imag isempty isequal iszero laplacian minus mrdivide mtimes norm
plus power real size times uminus uplus
```

Additional Julia coverage includes `test/ballfun/test_plotting.jl` and
`test/ballfunv/test_quiver.jl` and `test_subsref.jl`.

## Verification

ChebOp2 is merged. The 32 Helmholtz, one Poisson, and four Helmholtz
decomposition assertions that depend on `chebop2_bartelsStewart` are enabled.
MATLAB R2025a returned passing results for all 49 `ballfun` and all 25
`ballfunv` test files.

| Julia suite | Pass | Fail | Error | Broken |
|---|---:|---:|---:|---:|
| `test/ballfun` | 188 | 0 | 0 | 23 |
| `test/ballfunv` | 102 | 0 | 0 | 1 |
| `test/plotting` | 177 | 0 | 0 | 0 |

A headless Plots/GR run passed seven checks, including different rendered
wedge colors for `ballfun(0)` and `ballfun(2)` with fixed geometry and color
limits. The quiver renders cover default heads, markers, a colored dashed
LineSpec, and head suppression with `"."`.

The remaining broken checks exercise ports that are absent from this checkout.

| Dependency | Affected checks |
|---|---|
| `spherefun` constructors, `spherefun_coeffs2spherefun`, `coeffs2`, `spherefun_sphharm`, arithmetic and norms | `ballfun/test_feval` (2), `test_spherefun` (3), `test_sum` (2), `test_mean` (1), `test_solharm` (1), `test_helmholtz` (4) |
| `spherefunv` concatenation, `spherefunv_unormal`, `dot`, and `sum2` | `ballfunv/test_divergence` (1) |
| `diskfun` constructors, `diskfun_coeffs2diskfun`, subtraction and norms | `ballfun/test_diskfun` (6), `test_sum` (2), `test_mean` (2) |

The BallFun slice and boundary methods already call the corresponding
spherefun and diskfun interfaces. The test computations that need these
components are inside the marked assertions. The two off-center DiskFun slice
tests use two-argument callbacks and retain the upstream tolerances. All six
slice checks pass when the sibling DiskFun port is loaded in isolation.
Loading both sibling ports still requires resolving their shared `partition`
and `combine` method definitions.

## Numerical comparison

`tools/compare/cases_ballfun.jl` covers constructor lengths and coefficients,
real and complex tensor transforms, evaluation, sampling, arithmetic,
calculus, rotations, solid harmonics, the two Helmholtz boundary conditions,
and vector-field operators and decompositions.

At relative tolerance `1e-13`, the default FFTW build matched 42 of 43
cases. The theta length for `sin(x*y*z)` was 55 in Julia and 51 in MATLAB.
With the MATLAB R2025a FFTW 3.3.8 library, all 43 cases matched, including
zero numerical error in all three fixed-array tensor transform cases.

The transform code uses the merged matrix `mfft` and `mifft` directly.
For each transformed axis, the code reshapes the tensor so each transform
runs down a column. This preserves array-wide conjugate-symmetry detection
and uses the shared preallocated output and cached FFTW plans. The shared
layer also selects batched plans with the MATLAB FFTW library.

Two earlier comparison cases use values or norms for coefficients whose
lengths are sensitive to rounding. For `x.^2.*cos(y)-1`, MATLAB and Julia
can choose theta lengths of 41 and 29 even with MATLAB's FFTW because of
last-bit differences in the samples. The ported happiness check returns 41
when given MATLAB's coefficients. The toroidal scalar of the comparison
PT decomposition has theta lengths of 13 and 7 with agreement in values to
roughly `1e-16`.

## Julia interface and translation details

- The scalar and vector types are `BallFun` and `BallFunv`. Public constructors
  are `ballfun` and `ballfunv`. The static methods are `coeffs2vals(BallFun, X)`,
  `vals2coeffs(BallFun, X)`, `ballfun_solharm(l, m[, "complex"])`, and
  `ballfunv_PT2ballfunv(P, T; nargout = 1 | 2)`.
- Plain Julia handles evaluate pointwise. `VecOp` handles receive whole grids
  unless `"vectorize"` selects pointwise evaluation. Cartesian handles use
  the multiplication order in the MATLAB spherical-to-Cartesian formulas.
- `size(f::BallFun)` returns a tuple, empty for the empty ballfun.
  `size(v::BallFunv)` returns a 3-by-3 matrix, with one row per component.
  Scalar `feval` on a `BallFun` returns a number. `fevalm` takes a tensor grid.
  `feval(v::BallFunv, ...)` concatenates values along dimension 2 and call
  syntax follows MATLAB `subsref`, which concatenates vertically.
- `subsref` accepts a MATLAB-style `MStruct` or a vector of them. Each
  remaining index is applied to the result of the preceding one, including
  evaluation of a selected component and brace indexing of the component list.
- `PTdecomposition(v)` returns `(P, T)`. `HelmholtzDecomposition` selects
  its three- or four-output form with `nargout`. Scalar `times` is also
  accepted as a Julia convenience, with the same behavior as `mtimes`.
- `rotate` evaluates the retained integer orders of `besselj`. The MATLAB
  routine subsequently zeroes the remaining half-integer terms.
  `projectOntoBMCIII` uses the basic solution for its underdetermined
  systems to match MATLAB's backslash convention.
- The graphics methods return `ChebAxes` through the shared plotting
  interface. Parametric surfaces use polygon meshes with face colors from
  the sampled `CData` and the axes' color limits. For interpolated surfaces,
  the mesh renderer uses the mean of the four vertex samples as the face
  color. PlotUtils supplies the same colormap sampling used by Plots.
  Headlight, lighting, and material settings are stored in `ChebAxes`.
- Quiver shafts and heads share the scaled tip and use the same magnitude
  color. A LineSpec marker appears at the base of each vector and suppresses
  the head. An explicit LineSpec color or `Color` property sets the arrow
  color. Arrow geometry uses the shared Julia quiver scaling and renderer.
- In `test_feval`, MATLAB's final complex check uses an unthresholded
  residual as a Boolean. The existing Julia port checks the residual
  against the tolerance used by the other cases. `ballfunv/test_times`
  retains all five assignments, including the overwritten MATLAB checks.
