# Validation against MATLAB

## Running Julia tests

From the repository root, run the umbrella suite, select one or more original
component names, or request every suite with `all`.

```sh
OPENBLAS_NUM_THREADS=1 julia --project=. -e 'using Pkg; Pkg.test()'
OPENBLAS_NUM_THREADS=1 julia --project=. -e 'using Pkg; Pkg.test(; test_args=["chebfun", "chebop"])'
OPENBLAS_NUM_THREADS=1 julia --project=. -e 'using Pkg; Pkg.test(; test_args=["all"])'
```

Run an individual package from the umbrella development environment:

```sh
OPENBLAS_NUM_THREADS=1 julia --project=. -e 'using Pkg; Pkg.resolve(); Pkg.instantiate(); Pkg.test("ChebfunCore")'
```

You can also activate a package directly, for example with
`julia --project=lib/ChebfunCore -e 'using Pkg; Pkg.test()'`. Run a subset
by passing `test_args` with component names available in that package.
Tests that need types from several packages run in the highest package
they exercise. Root component selection includes all tests carrying that
component name.

The `chebfun3t` FFT parity checks run when FFTW 3.3.8 is active and
are skipped with the bundled FFTW. See [the FFTW preference setup](../matlab_differences.md#Bit-for-bit-FFT-parity-with-MATLAB).

Port each upstream `tests/<component>/test_<name>.m` file to its matching
Julia test file and preserve its checks and tolerance expressions. Reuse
the original random draws as fixtures when the particular sample points
affect the original tolerance. Store those draws in the Julia test data,
for example as Float64 words from MATLAB's `fprintf('%bx ', values)`.
Julia's ordinary test run uses the stored fixtures.

When a test fails, compare intermediate samples, coefficients, lengths or
ranks, and final values in MATLAB R2025a before changing the code. Mark a
check broken only with an identified reason and keep the original
tolerance. Capture deliberately omitted MATLAB-specific checks in comments.

## Comparing MATLAB and Julia

The [comparison harness](https://github.com/xuanzhaogao/chebfun.jl/tree/main/dev/matlab_compare)
runs paired snippets in one MATLAB batch and in Julia. It uses
`CHEBFUN_MATLAB` for the path to a checkout of the original Chebfun.
See its README for setup and case definitions.

The port was validated with the upstream tolerances and targeted comparisons
of coefficients, adaptive lengths, ranks, roots, integrals, and solver
outputs. When relative errors were dominated by near-zero reference
values, checks also compared the absolute error against the scale of the
problem. Replaying identical input samples helped isolate differences
due to platform math libraries from differences in the port.

## Coverage summary

The port audit used MATLAB Chebfun revision `7574c7768` and Julia baseline
`aa8e5f9`. The counts below cover the audited root, class, and private
source files. A source mapping can be a function, an operator overload,
an inherited method, or equivalent Julia infrastructure. Several
MATLAB files can map to the same Julia file. Test counts are files,
including cases moved into the plotting suite, and differ from the
number of runtime assertions.

| Component | MATLAB source files | Julia source mappings | MATLAB test files | Julia test counterparts |
| --- | ---: | ---: | ---: | ---: |
| Root utilities and test entry points | 101 | 101 | 51 | 51 |
| ChebTech | 118 | 118 | 67 | 67 |
| TrigTech | 87 | 87 | 53 | 53 |
| SingFun | 76 | 76 | 24 | 24 |
| ClassicFun and local intervals | 107 | 107 | 38 | 38 |
| DeltaFun | 65 | 65 | 19 | 19 |
| ChebFun, domains, and preferences | 295 | 295 | 165 | 165 |
| LinOp, blocks, and discretizations | 173 | 170 | 42 | 42 |
| ChebOp, AD, and parsing | 83 | 83 | 130 | 130 |
| ChebFun2 and separable approximations | 270 | 270 | 110 | 110 |
| ChebFun3, vector, and tensor | 193 | 193 | 116 | 116 |
| ChebOp2 | 28 | 28 | 30 | 30 |
| SphereFun and SphereFunv | 164 | 164 | 61 | 61 |
| DiskFun and DiskFunv | 162 | 162 | 68 | 68 |
| BallFun and BallFunv | 93 | 93 | 74 | 74 |
| **Total** | 2015 | 2012 | 1048 | 1048 |

The three source files without mappings are `mtimes`, `plus`, and unary
`uminus` for MATLAB `valsDiscretization`. Each upstream method recurses
until MATLAB raises a stack overflow. Julia's test runner handles
component selection and reports outcomes through Julia's Test interface.
The audit predates the `ode78`, `ode89`, and function-handle `quad2d`
implementations. Their original checks are enabled in the current suite.

The following counts supplement the audit. Julia test files include
additional regressions, such as the coordinate tuple and choreography tests.

| Component | MATLAB source files | Julia implementation files | MATLAB test files | Julia test files |
| --- | ---: | ---: | ---: | ---: |
| `+cheb` and `src/cheb/` | 19 | 14 | 8 | 11 |
| SPIN classes and drivers and `src/spin/` | 85 | 9 | 14 | 17 |

The MATLAB `+cheb` count includes its readme script. Julia implementation
counts exclude the component include files. Julia-only ODE solver
regressions also have their own suite.

## Remaining broken checks

- `lib/ChebfunMultivariate/test/chebfun/test_compose_chebfuns.jl`, periodic composition with a
  ChebFun3 vector field. MKL and OpenBLAS produce different DEIM pivots
  after QR of identical ChebFun3 fibers. The test retains its
  `10eps()` tolerance. See [porting notes](porting_notes.md).

The `lib/ChebfunSpin/test/spinscheme/test_startMultistep.jl` fallback marks the spherical
multistep comparison broken only in an integration that lacks SphereFun.
A full package load runs the spherical assertion.
