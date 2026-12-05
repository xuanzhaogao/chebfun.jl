# Chebfun.jl

Chebfun.jl is a Julia port of MATLAB Chebfun. It represents functions by
adaptive polynomial or Fourier series so you can evaluate, differentiate,
integrate, and solve equations with functions as Julia objects. The port
follows Chebfun's algorithms and uses the original test tolerances.
[MATLAB Chebfun](https://www.chebfun.org/).

## Installation

Use Julia 1.11 or later. Clone the repository and develop the checkout in
your Julia environment.

```julia
using Pkg
Pkg.develop(path="/path/to/chebfun.jl")
```

For the figures in this guide, also run `Pkg.add("CairoMakie")`. Loading
CairoMakie activates the plotting extension.

## Quick start

Construct a function, find its roots and integral, then plot the roots on
the curve.

```julia
using Chebfun
import CairoMakie as CM
f = chebfun(x -> exp(x) * (x^2 - 0.25))
r = roots(f)
area = sum(f)
slope = diff(f)(0.5)
fig, ax, _ = CM.lines(f; axis=(; xlabel="x", ylabel="f(x)"))
CM.hlines!(ax, [0.0]; color=:gray, linestyle=:dash)
CM.scatter!(ax, r, f(r); color=:darkorange, markersize=10)
fig
```

![An exponential times a quadratic on the interval from −1 to 1, with dots at its two roots](assets/quick-start.png)

## What you can compute

- Build piecewise or periodic functions, work with continuous columns, and
  compute polynomial and rational approximants. [Functions on intervals](usage.md#Functions-on-intervals).
- Solve boundary value and eigenvalue problems or integrate initial value
  problems. [ODEs and operators](usage.md#ODEs-and-operators).
- Use low-rank functions and vector fields on rectangles and boxes.
  [Functions in 2D and 3D](usage.md#Functions-in-2D-and-3D).
- Compute on the unit sphere, disk, and ball, and evolve semilinear PDEs on
  periodic domains or the sphere. [Curved domains](usage.md#Sphere,-disk,-and-ball)
  · [Time-dependent PDEs](usage.md#Time-dependent-PDEs).
- Construct typed series, interpolation grids, and quadrature rules.
  [Native typed API](usage.md#Native-typed-API).

See [Method](method.md) for the algorithms, [Examples](examples.md) for
worked problems, and [Accuracy and cost](accuracy.md) for MATLAB comparisons.

## Package layout

Load the umbrella package with `using Chebfun`. It reexports the numerical
API, provides the `cheb` galleries and coordinate helpers, and hosts the
Makie extension. The six numerical sub-packages live in `lib/`.

| Package | Responsibility |
| --- | --- |
| `ChebfunCore` | Chebyshev and Fourier series, grids, quadrature, and transforms |
| `Chebfun1D` | Piecewise interval functions, quasimatrices, and rational approximation |
| `ChebfunOperators` | Differential operators, discretizations, and ODE solvers |
| `ChebfunMultivariate` | Functions and PDE operators on rectangles and boxes |
| `ChebfunGeometries` | Functions and vector fields on the sphere, disk, and ball |
| `ChebfunSpin` | Time steppers for stiff semilinear PDEs |

## Citation and credits

Chebfun.jl builds on the work of the original Chebfun team. The port is
MIT-licensed and retains the original BSD 3-Clause notice for portions
derived from MATLAB Chebfun, copyright 2017 The Chancellor, Masters and
Scholars of the University of Oxford, and the Chebfun Developers.
[Chebfun team](https://www.chebfun.org/about/people.html) ·
[License](https://github.com/xuanzhaogao/chebfun.jl/blob/main/LICENSE).

If you use this port in published work, please acknowledge Chebfun and cite
T. A. Driscoll, N. Hale, and L. N. Trefethen (eds.), *Chebfun Guide*,
Pafnuty Publications, Oxford, 2014.
[Chebfun Guide](https://www.chebfun.org/docs/guide/).
