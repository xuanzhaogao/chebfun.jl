# Architecture and porting conventions

Port the BSD-licensed Chebfun sources line by line. Preserve the algorithm,
evaluation order, tolerance, positional arguments, and option spellings.
Keep the substance of the MATLAB help text in Julia docstrings.

## Package layout

The repository has six numerical packages under `lib/` and the `Chebfun`
umbrella at the root. Each package has its own `Project.toml`, source entry
point, and tests. Local dependencies use relative `[sources]` paths. The
umbrella preserves the original exports and qualified compatibility names.

| Package | Responsibility |
| --- | --- |
| `ChebfunCore` | MATLAB compatibility helpers, `chebfunpref`, shared abstract types, Chebyshev and Fourier technologies, points, quadrature, transforms, and numerical matrix routines |
| `Chebfun1D` | Singular and mapped pieces, delta distributions, domains, piecewise and array-valued functions, quasimatrices, and rational approximation |
| `ChebfunOperators` | Linear operators and discretizations, ChebOp, automatic differentiation, syntax trees, operator parsing, and ODE and PDE solvers |
| `ChebfunMultivariate` | Separable approximations, functions and vector fields on rectangles and boxes, ChebFun3t, and ChebOp2 |
| `ChebfunGeometries` | Functions and vector fields on the sphere, disk, and ball |
| `ChebfunSpin` | SPIN operators, preferences, schemes, and time-dependent PDE solvers |
| `Chebfun` | Public compatibility API, `cheb` galleries and coordinate helpers, and the Makie extension |

Each arrow points from a package to a direct dependency.

```text
Chebfun              → Core, 1D, Operators, Multivariate, Geometries, Spin
ChebfunSpin          → Core, 1D, Operators, Multivariate, Geometries
ChebfunGeometries    → Core, 1D, Operators, Multivariate
ChebfunMultivariate  → Core, 1D, Operators
ChebfunOperators     → Core, 1D
Chebfun1D            → Core
ChebfunCore
```

A shared generic has one binding. Higher packages explicitly import it and
add methods for their own types. Public constructors live with the types
they create. When a lower-package algorithm needs a higher-package
constructor, the higher package registers the factory in its `__init__`.
This applies to value discretizations in Core and to vertical concatenation,
Kronecker products, and operator-dependent Domain methods in 1D.

The numerical PSWF coefficients and `pswfpts` live in Core. The public
`pswf` wrapper and `intmat` live in 1D because the original algorithms use
ChebFun construction. The `trigdouble` PDE worker lives with
`chebdouble` in Operators. The `scribble`, `scribble2`, and
`cheblogo` entry points live in the packages that construct or render
their results.

Component source includes stay under each package's `src/<component>/`.
The 1D source groups separate construction, structure, arithmetic, calculus,
linear algebra, and approximation. Its ODE and PDE methods live in
Operators. Tests that exercise a higher-level type live with that type's
package and keep their original component name. See the
[validation guide](validation.md) and [roadmap](roadmap.md).

## Plotting extension

Chebfun declares Makie as a weak dependency. A Makie backend loads Makie
and activates `ChebfunMakieExt`. CairoMakie is a test dependency and runs
the headless plotting suite. The numerical package has no plotting
imports. Makie supplies the axes, layouts, recipe interface, and drawing
primitives used by the extension.

The extension's `ChebAxes` methods record MATLAB graphics properties and
sampled data. Keep sampling, contour matrices, and quiver scaling
independent of the renderer. `makie.jl` connects Chebfun objects to Makie's
conversion and recipe APIs. `render.jl` turns recorded graphics into
Makie primitives. Numerical contour algorithms used by rootfinding
remain with the multivariate numerical code.

## Core data model

A `ChebFun` holds breakpoints, one `Fun` per interval, and explicit
breakpoint values. A `ClassicFun <: Fun` (`BndFun` or `UnbndFun`) maps
the interval to the local domain and stores a `OneFun`. Smooth local
representations are `ChebTech1` and `ChebTech2` (both `ChebTech <:
SmoothFun`) or `TrigTech <: SmoothFun`. A `SingFun <: OneFun` combines
endpoint exponents with a smooth part. A `DeltaFun <: Fun` combines a
classical part with Dirac masses and derivatives.

- A single `ChebFun` can have several columns in each piece.
  A `Quasimatrix` holds a `Vector{ChebFun}` of separate columns. Use
  `numel(F)` and `F.columns[k]` when porting MATLAB object-array logic.
- Julia class instances use mutable structs. Preserve MATLAB value
  semantics by calling `copy(f)` before assigning to argument fields, and
  copy any nested array or struct before mutating it. `copy(f)` is shallow.
- Use `floatmat` for numeric storage. An `n × m` coefficient or value
  matrix has one column per function component. A vector becomes a column,
  and an all-real complex result narrows to real storage.
- MATLAB row vectors are `1 × m` matrices when shape matters, especially
  for scales, tolerances, endpoint values, and broadcasting. Use
  `rowmat`, `colmat`, and `colvec` for explicit conversions.
- `MStruct` provides dictionary-backed property access for MATLAB structs.
  Use `chebfunpref()` for a fresh copy of the current defaults and
  `techPref(T, pref)` to retrieve technology-specific options.

## Callbacks and dispatch

Julia callbacks are pointwise. Use `VecOp` for an array-consuming callback,
especially when porting code that combines several vectorized evaluations.
`evalop(op, x)` and `feval_mat(f, x)` produce `n × m` outputs.
`applyelem` and `opcompose` preserve the distinction between pointwise
and array callbacks. `ValsCoeffs(values, coeffs)` represents the MATLAB
technology constructor's cell input `{values, coeffs}`.

Use the [MATLAB calling conventions](../matlab_differences.md) for constructors
and outputs. Extend Base or LinearAlgebra methods where the meaning matches.
Dispatch shared static methods on the class type and use `<class>_<method>`
for one-off public static methods. Prefix private helpers with
`_<class>_` and search current sources for an existing method before adding
one. Method overwrites prevent package precompilation.

Define mixed-type methods in the superior MATLAB class's component, with
both argument orders where the upstream method handles them. Julia's
undotted operators follow MATLAB's matrix operations. Dotted operations
on Chebfun objects evaluate eagerly through the MATLAB-named methods
`times`, `rdivide`, `ldivide`, `power`, and related functions.

## Latency and type stability

Keep option parsing and representation selection outside numerical kernels.
An `MStruct` lookup can return any type. Use concrete types for normalized
values and dispatch on the selected representation before doing array
arithmetic. Reuse constructor setup across callback types and specialize
where a callback is evaluated on sample points. Chebfun limits speculative
inference when argument types are unknown and specializes dispatch when
the types are known.

The owning packages’ `src/precompile.jl` files exercise the quick-start constructors, calculus and
arithmetic, the local polynomial, trigonometric and singular technologies,
and a linear boundary value problem. Keep workload inputs small and check
fresh-session latency and warmed runtime with Julia's default flags when
changing a hot path.

## Numeric compatibility

- Use `mfft` and `mifft` in `lib/ChebfunCore/src/compat/fft.jl` for transforms. They wrap
  FFTW.jl plans and preserve MATLAB's default dimension, length handling,
  and real or conjugate-symmetric transform paths. Keep real input real
  before the transform. Select the library for
  [bit-for-bit FFT parity](../matlab_differences.md#Bit-for-bit-FFT-parity-with-MATLAB)
  through `FFTW_jll` preferences.
- Use `msum`, `mmean`, `mprod`, `mmax`, `mmin`, `many`, `mall`,
  and `mcumsum` for MATLAB's default-dimension reductions. `msum`
  also follows MATLAB's summation order. Use `mnorm` for matrix operator
  norms and the `mmax` family for NaN-ignoring extrema.
- Use `mround` for ties away from zero, `linspace` for MATLAB grid
  rounding, and `mpower` for elementwise powers where sample bits matter.
  Collect a range before floating-point arithmetic when MATLAB materializes
  its entries. Convert numeric arguments to floats when MATLAB would use
  doubles, and use integers for indices and sizes.
- Use the MATLAB-compatible elementary functions (`mexp`, `mlog`,
  `msqrt`, `macos`, and related helpers) for the original branch
  conventions and rounding. Construct complex infinities explicitly with
  `complex(re, im)` to avoid a spurious `0 * Inf`.
- Use `msort`, `msortperm`, and `munique` for MATLAB complex ordering
  or sorted uniqueness. Use `mtrue(A)` for an array condition.
- Use `vec(A)` for `A(:)`, and a range such as `A[:, k:k]` to
  preserve a single matrix column. Check `nothing` as well as empty
  arrays for MATLAB placeholder arguments.
- Preserve identifiers through `cheb_error` and `cheb_warn`. Use
  `with_warnings_off` for scoped warning suppression.

## Clean-room MATLAB compatibility

Only the BSD-licensed Chebfun sources are inputs to the line-by-line
translation. Implement MathWorks built-ins from public documentation or
published algorithms. Use black-box MATLAB output to compare behavior
and never copy or transliterate proprietary toolbox sources. For example,
the function-handle `quad2d` uses Shampine's published TwoD algorithm, and
`ode78` and `ode89` use published Verner pairs.

See [validation](validation.md) for the test and MATLAB comparison workflow.

## Build the documentation

From the repository root, run `make init` to prepare the umbrella, library,
and documentation environments, or `make init-docs` to prepare only the
documentation environment. Run `make docs` and open `docs/build/index.html`,
or run `make serve` for a live preview at `http://localhost:8000`.
`make serve` installs LiveServer in the shared `@liveserver` environment
if needed. Run `make figures` to regenerate the documentation figures.
