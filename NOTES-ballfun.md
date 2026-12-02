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
| `plot`, `plotcoeffs`, `slice`, `surf` | `plotdata.jl`, `plotting.jl`, `recipes.jl` |

| `@ballfunv` files | Julia file |
|---|---|
| `ballfunv`, `conj`, `cross`, `curl`, `disp`, `display`, `div`, `divergence`, `dot`, `feval`, `fevalm`, `get`, `imag`, `isempty`, `isequal`, `iszero`, `laplacian`, `minus`, `mrdivide`, `mtimes`, `norm`, `plus`, `power`, `real`, `size`, `subsref`, `times`, `uminus`, `uplus` | `types.jl`, `ballfunv.jl`, `feval.jl` (structured subscripts) |
| `HelmholtzDecomposition`, `PT2ballfunv`, `PTdecomposition` | `ptdecomposition.jl` |
| `quiver`, `quiver3` | `plotdata.jl`, `plotting.jl`, `recipes.jl` |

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
`test/ballfunv/test_quiver.jl` and `test_subsref.jl`. The opt-in
`test/ballfun/render_gr.jl` exercises PNG export with Plots and GR.

## Verification

ChebOp2 is merged. The 32 Helmholtz, one Poisson, and four Helmholtz
decomposition assertions that depend on `chebop2_bartelsStewart` are enabled.
The round 2 MATLAB R2025a run passed all 49 `ballfun` and all 25 `ballfunv`
test files. Round 3 R2025a probes covered structured cell indexing, quiver
argument order, and color limits. For the constant field `[2, 3, 4]`,
`"numpts", 5.0` produces ten arrows and sets the color limits to
`[0, sqrt(29)]`. Adding `"DisplayName", "r"` keeps automatic limits
`[0, 1]` because the scanner encounters a color token.

| Julia 1.13 suite, round 3 | Pass | Fail | Error | Broken |
|---|---:|---:|---:|---:|
| `test/ballfun` | 187 | 0 | 0 | 23 |
| `test/ballfunv` | 144 | 0 | 0 | 1 |
| `test/plotting` | 177 | 0 | 0 | 0 |
| `test/ballfun/render_gr.jl` | 26 | 0 | 0 | 0 |

Headless Plots/GR verifies the default, `WedgeAz`, and `WedgePol` entry
points. The surface checks sample the requested gradient at the normalized
face values and save PNGs with two gradients and two color limits. The
quiver checks save `"r--o"` plots and inspect magnitude colors, base
markers, and tail displacements for positive, zero, and negative scales.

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

In the round 2 run at relative tolerance `1e-13`, the default FFTW build
matched 42 of 43 cases. The theta length for `sin(x*y*z)` was 55 in Julia
and 51 in MATLAB.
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
  Constructor examples 8, 11, and 12 compare these two paths at
  `pref.techPrefs.chebfuneps`.
- `size(f::BallFun)` returns a tuple, empty for the empty ballfun.
  `size(v::BallFunv)` returns a 3-by-3 matrix, with one row per component.
  Scalar `feval` on a `BallFun` returns a number. `fevalm` takes a tensor grid.
  `feval(v::BallFunv, ...)` concatenates values along dimension 2 and call
  syntax follows MATLAB `subsref`, which concatenates vertically.
- `subsref` accepts a MATLAB-style `MStruct` or a vector of them. Parentheses
  index the components as a 1-by-3 cell array. One-output brace indexing
  returns the first selected component. In a chain, intermediate braces
  must select exactly one component.
  The explicit `components{2}(0,0,0)` chain raises `MATLAB:badsubscript`
  because the dot branch reapplies the trailing subscript to the result.
  The explicit `v(2)(0,0,0)` chain returns the second component's value.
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
  color. Plots color and color-limit overrides feed the mesh face colors.
  Headlight, lighting, and material settings are stored in `ChebAxes`.
  Both wedge modes warn and raise `MATLAB:surfchk:ComplexData` for complex
  surface samples. The default plot and `slice` warn and use the real part.
- Quiver point lists use the coordinate ranges divided by the square root
  of the point count for autoscaling. Nonpositive scales use the original
  vector components. Shafts and heads share the scaled tip and magnitude
  color. A LineSpec marker appears at the base and disables the head by
  default. A standalone color or `Color` property overrides magnitude
  coloring. A combined LineSpec such as `"r--o"` retains magnitude colors
  on the shafts and uses its color for the markers. The renderer approximates
  MATLAB's head geometry with two segments. The scanner consumes values
  with `"numpts"` and `"Color"` and handles other tokens individually.
  Integer-valued point counts such as `5.0` are accepted. An all-zero field
  raises `MATLAB:rulerFunctions:InvalidNumericLimits` with magnitude coloring.
- In `test_feval`, MATLAB's final complex check uses an unthresholded
  residual as a Boolean. The existing Julia port checks the residual
  against the tolerance used by the other cases. `ballfunv/test_times`
  retains all five assignments, including the overwritten MATLAB checks.

## Plotting integration

The shared `ChebAxes` recipe dispatches to a graphics object's registered
`_PlotSeries` callback with the active recipe attributes and PlotUtils.
The callback renders the BallFun meshes and BallFunv arrows through Plots.
The project and both manifests include the PlotUtils dependency.

Run the PNG regression with Plots installed in an additional environment.

```sh
mkdir -p /tmp/codex-ballfun/plots-env
julia --startup-file=no --project=/tmp/codex-ballfun/plots-env -e 'using Pkg; Pkg.add("Plots")'
TMPDIR=/tmp/codex-ballfun GKSwstype=100 OPENBLAS_NUM_THREADS=1 \
  JULIA_LOAD_PATH="@:/tmp/codex-ballfun/plots-env:@stdlib" \
  julia --startup-file=no --project=. test/ballfun/render_gr.jl
```
