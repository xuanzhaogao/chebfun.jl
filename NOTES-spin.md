# SPIN port notes

The numerical ports of `@spinoperator`, `@spinop`, `@spinop2`, `@spinop3`,
`@spinopsphere`, `@spinpreference`, `@spinpref*`, `@spinscheme`,
`@expinteg`, and `@imex` live in `src/spin/`. The top-level functions are
`spin`, `spin2`, `spin3`, `spinsphere`, and `spincomp`.
The source license is retained in `src/spin/LICENSE.txt`.

| Files | MATLAB algorithms |
|---|---|
| `spinoperator.jl`, `solvepde.jl` | Spatial operator evaluation and properties, split nonlinear term, initial histories, fixed time stepping, dealiasing, and solution reconstruction |
| `operators.jl`, `discretize.jl` | Demo operators and initial conditions, Fourier grids and transforms, TrigSpec and double Fourier sphere discretizations, contour nodes |
| `schemes.jl`, `expinteg_coeffs.jl` | 31 exponential integrators, LIRK4 and IMEXBDF4, contour quadrature, internal stages and multistep startup |
| `preferences.jl`, `entrypoints.jl` | Preference objects, demo defaults, entry-point parsing and numerical scheme comparison |

Time stepping accepts MATLAB's plot preferences, including `"plot", "movie"`
and `"plot", "waterfall"`, and runs the numerical path of `"plot", "off"`.
The movie initialization and update methods are deferred with plotting.

Use Julia closures for the operator handles. Nonlinear handles act on a
grid of values during time stepping, so use dotted operations for pointwise
algebra. The scalar 1D nonlinear differentiation order is taken from the
`diff` call in the closure, including `Base.diff` and `Chebfun.diff`.
Lowered-code substitution preserves captured parameters while extracting
the part that acts on values. In higher dimensions the constant coefficients
of the linear operator are obtained by applying the same harmonic
substitutions as MATLAB to the closure. The probe carries each substituted
scalar value through linear arithmetic and nested harmonic calls, including
`lap(0.25*u)`, `lap(u + u)` and `lap(lap(u))`.

The solver keeps variables in blocks along the first dimension of the
computational array. The sphere stores each variable's DFS coefficients
in a vector and uses sparse LU factorizations for the IMEX stages.
Requested output times are matched to fixed time steps with MATLAB's
`1e-10` threshold. The MATLAB numerical path applies dealiasing to
saved snapshots after assigning the time-stepping history.

There are 14 MATLAB files in the nine scoped test directories at this
reference revision. The ports mirror those basenames and retain their
original tolerance thresholds. Constructor checks that test the text of
MATLAB anonymous functions exercise the corresponding Julia handles.
Three additional test files cover scaled Laplacians in 2D, 3D and on the sphere.

## Scheme coefficient parity

Against MATLAB R2025a, the 4,240 populated scalar entries of `A`, `B`,
`C`, `E`, `U` and `V` across all 31 exponential schemes agreed within
`3.54e-16` on real spectra and `4.03e-15` on complex spectra. These probes
used `N=4`, `dt=0.0125` and `M=32` with `L=[-40,-3,-1,0]` and then with
imaginary parts `[31,4,-1,0]` added to `L`.

Review round 2 compared 168,720 coefficient entries across all 31 schemes
on real and complex spectra in 1D, 2D and 3D. The maximum absolute
difference from MATLAB R2025a was `4.04e-15`.

With `N=8` and `dt=5e-4` on the sphere, one LIRK4 step and one IMEXBDF4
step (including three LIRK4 startup steps) were compared to MATLAB
using two independent Fourier states. Maximum absolute errors across
each solution and nonlinear coefficient vector were:

| Spherical test | LIRK4 | IMEXBDF4 |
|---|---:|---:|
| Allen–Cahn-type real state | `3.33e-16` | `6.61e-16` |
| Ginzburg–Landau-type complex state | `1.11e-16` | `7.84e-16` |

## Final-value parity

The following fixed-step runs use MATLAB R2025a with plotting off. Errors are
measured on the common Fourier grid after constructing the output functions.
The spherical case uses a 17-by-33 colatitude/longitude mesh instead. The
relative error is the maximum absolute difference divided by the maximum
absolute reference value. Periodic coefficient errors use the normalized
FFT of the difference on the shared grid, calculated per variable.

| Problem and scheme | N | dt | Final time | Max absolute value error | Max relative value error | Max absolute coefficient error |
|---|---:|---:|---:|---:|---:|---:|
| KdV, ETDRK4 | 256 | `1e-7` | `1e-6` | `3.87e-12` | `2.10e-15` | `5.10e-14` |
| KdV, PECEC736 | 256 | `1e-7` | `1e-6` | `4.09e-12` | `2.23e-15` | `5.77e-14` |
| Allen–Cahn, ETDRK4 | 256 | `0.1` | `2` | `1.39e-15` | `1.50e-15` | `1.03e-16` |
| Cahn–Hilliard, ETDRK4 | 256 | `0.02` | `0.4` | `7.77e-16` | `9.56e-16` | `5.75e-17` |
| 2D Gray–Scott, ETDRK4 | 64 | `0.01` | `0.1` | `2.00e-15` | `2.00e-15` | `7.32e-17` |
| 2D Gray–Scott, PECEC736 | 64 | `0.01` | `0.1` | `1.44e-15` | `1.44e-15` | `5.21e-17` |
| 2D Ginzburg–Landau, ETDRK4 | 128 | `0.1` | `10` | `5.49e-14` | `5.50e-14` | `7.45e-16` |
| 3D Ginzburg–Landau, ETDRK4 | 32 | `0.1` | `0.1` | `1.87e-15` | `5.72e-15` | `6.41e-18` |
| 3D Ginzburg–Landau, ETDRK4 | 32 | `0.1` | `1` | `5.23e-16` | `3.05e-15` | `5.83e-18` |
| 3D Ginzburg–Landau, ETDRK4 | 32 | `0.1` | `10` | `3.57e-14` | `3.59e-14` | `8.12e-16` |
| Spherical Allen–Cahn, LIRK4 | 128 | `5e-4` | `0.005` | `4.80e-13` | `4.82e-13` | `4.32e-15` |
| Spherical Allen–Cahn, IMEXBDF4 | 128 | `5e-4` | `0.005` | `8.13e-13` | `8.17e-13` | |

The 2D Ginzburg–Landau comparison reconstructs the seeded MATLAB initial
condition from its grid values. The 3D rows use the same raw `0.1*randn`
tensor in both implementations. Reconstructing the 3D initial condition
from its MATLAB grid values added a transform round trip and gave
`8.34e-14` maximum absolute error at time 10.

The spherical LIRK4 coefficient error uses the same initial DFS coefficients in
both implementations and measures the states before constructing the
output functions. The maximum coefficient difference was `2.42e-15` after
the first step and `4.32e-15` after the tenth. The inverse transform of
these coefficient differences accounts for most of the sample error, with
maximum grid value difference `4.64e-13` after the tenth step.

For `spincomp` on Allen–Cahn with `N=64`, `tspan=[0, 0.8]`,
`dt=[0.1, 0.05]` and ETDRK4/Lawson4, the returned error matrices agreed
to `4.15e-16` maximum absolute difference.

Standalone spatial comparisons with `N=7` and `N=8` gave exact KdV
linear and nonlinear differentiation symbols and contour points within
`3.57e-15`. The coupled spherical matrix agreed within `2.78e-17` for
real and complex Laplacian coefficients, and the DFS coefficient
transform within `3.63e-16`.

The multidimensional periodic discretizations retain MATLAB's use of the
first interval length in the Laplacian symbol for all directions. They
also retain MATLAB's harmonic substitutions when both fourth and fifth
Laplacian powers are present.

In review round 1, the full `lap(0.25*u)` discretizations at `N=16`
matched MATLAB R2025a exactly in 2D, 3D and on the sphere. With initial
data `sin(x)*sin(y)` on `[0, 2π]^2`, `dt=0.01` and final time `0.04`,
the Julia and MATLAB `spin2` results at `(0.5, 0.5)` differed by `5.55e-17`.

Review round 2 reran the Julia demos against the saved MATLAB R2025a grids.
The 3D Ginzburg–Landau case uses the same deterministic
`0.1*sin(1:N^3)` input tensor in both implementations.

| Problem and scheme | N | dt | Final time | Max absolute error | Max relative error |
|---|---:|---:|---:|---:|---:|
| KdV, PECEC736 | 256 | `1e-7` | `1e-6` | `2.50e-12` | `1.36e-15` |
| Allen–Cahn, ETDRK4 | 256 | `0.1` | `2` | `1.55e-15` | `1.68e-15` |
| 2D Gray–Scott, PECEC736 | 64 | `0.01` | `0.1` | `1.22e-15` | `1.22e-15` |
| 3D Ginzburg–Landau, ETDRK4 | 32 | `0.1` | `1` | `4.21e-14` | `2.33e-13` |

At `N=16` on `[0, 2π]^d` for `d=2,3`, the full Fourier symbols for
`lap(u + u)`, `lap(lap(u))` and `lap((u + u) - u)` matched MATLAB R2025a
exactly. For the 1D problem with `L(u) = diff(u, 2)`, nonlinear term
`diff(u.^2, 2)` and initial data `sin(x)`, both qualified Julia forms
gave `Nc[2] = -1`. With `N=16`, `dt=0.01` and final time `0.04`,
the maximum difference on the full Fourier grid was `4.44e-16`.

Review round 2 checked the public helpers against MATLAB R2025a at `z = -5`.
The phi values at indices `3.0`, `22` and `172`, and the gamma values at
`(3.0, 5.0)` and `(3, 10^8)`, agreed exactly. Phi accumulates the factorial
in double precision, including its rounding and overflow to infinity.
Gamma computes the binomial in arbitrary-precision integers before
converting the constant to double precision.

## Test results

Review round 2 used Julia 1.13.0 with `OPENBLAS_NUM_THREADS=1`.

| Suite | Pass | Fail | Error | Broken |
|---|---:|---:|---:|---:|
| spinop | 10 | 0 | 0 | 0 |
| spinop2 | 11 | 0 | 0 | 0 |
| spinop3 | 7 | 0 | 0 | 0 |
| spinopsphere | 3 | 0 | 0 | 3 |
| spinpref | 8 | 0 | 0 | 0 |
| spinpref2 | 9 | 0 | 0 | 0 |
| spinpref3 | 9 | 0 | 0 | 0 |
| spinprefsphere | 7 | 0 | 0 | 0 |
| spinscheme | 11 | 0 | 0 | 1 |
| chebop | 639 | 0 | 0 | 0 |
| linop | 101 | 0 | 0 | 0 |
| Total | 815 | 0 | 0 | 4 |

The four broken checks are limited to cases that construct or evaluate
`SphereFun` objects. This worktree predates the `spherefun` merge.

MATLAB R2025a passed all 60 upstream checks in round 2. A scratch-only load of the
pending `spherefun` component at `a1d2431` enabled the spherical comparisons
above and passed the four dependency-gated checks at their original
tolerances. The spherical multistep discrepancy was `1.62e-11` in Julia
versus `1.06e-11` in MATLAB, both below the `1e-10` threshold.
The review round 2 scratch run with `spherefun` passed 9 checks, including
all four dependency-gated checks at their original tolerances.

The scheme probes ran 493 additional checks, including every exponential
scheme on two-variable coefficient arrays in all three periodic dimensions.

## Integration change

`src/linop/chebmatrix.jl` restores MATLAB's norm exception for ChebFun2 and
ChebFun3 blocks. The 2D Gray–Scott multistep comparison returns a
ChebMatrix of ChebFun2 blocks whose nominal sizes are infinite.
Review round 2 changes are confined to the SPIN source, tests and notes.
