# Architecture and porting conventions

Port the BSD-licensed Chebfun sources line by line. Preserve the algorithm,
evaluation order, tolerance, positional arguments, and option spellings.
Keep the substance of the MATLAB help text in Julia docstrings.

## Component layout

`src/Chebfun.jl` loads the compatibility helpers and core types, then all
component type files before the component method entry points. Each
`src/<component>/include.jl` loads its implementation and exports.
`test/<component>/runtests.jl` loads the matching tests. The
[coverage summary](validation.md) maps components to upstream classes.

| Location | Responsibility |
| --- | --- |
| `src/types_core.jl`, `src/pref/` | Shared types and Chebfun preferences |
| `src/compat/` | MATLAB numeric and array semantics, structs, warnings, errors, and broadcasting |
| `src/toplevel/`, `src/odesolvers/` | Points, transforms, quadrature, and compatible ODE solver interfaces |
| `src/chebtech/`, `src/trigtech/`, `src/singfun/` | Local polynomial, trigonometric, and singular representations |
| `src/classicfun/`, `src/deltafun/`, `src/chebfun/` | Mapped intervals, point distributions, piecewise and array-valued functions |
| `src/linop/`, `src/chebop/`, `src/chebop2/` | Operator blocks and discretizations, automatic differentiation, and differential equations |
| `src/chebfun2/`, `src/chebfun3/`, `src/spherefun/`, `src/diskfun/`, `src/ballfun/` | Multivariate representations |
| `src/spin/`, `src/cheb/` | Time stepping for stiff PDEs, galleries and coordinate helpers |
| `ext/ChebfunMakieExt/` | Plotting data, MATLAB-style graphics properties, and Makie rendering |

The 1D `chebfun` component has separate entry points for construction,
structure, arithmetic, calculus, linear algebra, approximation, and ODEs.
The `chebop` component separates `ad/` (automatic differentiation, syntax
trees, and parser) from `chebop/` (operators and solvers).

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
remain in the core.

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

`src/precompile.jl` exercises the quick-start constructors, calculus and
arithmetic, the local polynomial, trigonometric and singular technologies,
and a linear boundary value problem. Keep workload inputs small and check
fresh-session latency and warmed runtime with Julia's default flags when
changing a hot path.

## Numeric compatibility

- Use `mfft` and `mifft` in `src/compat/fft.jl` for transforms. They wrap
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

Run these commands from the repository root. Open `docs/build/index.html`
to preview the result.

```sh
julia --project=docs -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
julia --project=docs docs/make.jl
```
