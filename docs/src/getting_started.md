# Getting started

## Install Chebfun.jl

Use Julia 1.11 or later. From a checkout of the monorepo, run the following
in your Julia environment.

```julia
using Pkg
Pkg.develop(path="/path/to/chebfun.jl")
```

## Approximate and evaluate a function

Pass a scalar callback and its domain to `chebfun`. The constructor
samples the callback and chooses the representation length adaptively.
Call the result at a point or a vector of points.

```julia
using Chebfun

f = chebfun(x -> sin(3x), [0, 2])
f(0.5)
f([0, 0.5, 1.0])
roots(f)
sum(f)         # Integral over [0, 2]
diff(f)(0.5)   # Derivative at x = 0.5
```

## Native API

Use `approximate` to fit a local Chebyshev or period-two Fourier series on
`[-1, 1]`. Use `from_values` for samples in grid order or
`from_coefficients` for a known expansion. Pass an
`ApproximationOptions` value to control adaptive construction or to
interpolate at a fixed length. Vector data represent scalar output, and
matrix columns represent components.

```jldoctest native
julia> using Chebfun

julia> f = from_coefficients(Chebyshev2, [0.5, 0.0, 0.5]);  # x²

julia> f(0.5)
0.25

julia> diff(f)(0.5)
1.0

julia> isapprox(cumsum(f)(-1.0), 0.0; atol=8eps())
true

julia> sum(f) ≈ 2/3
true

julia> g = approximate(FourierSeries, cospi);

julia> g(0.25) ≈ cospi(0.25)
true
```

Call a series with a vector of points for batch evaluation. To reuse a
destination, call `evaluate!`. Eligible large calls use available Julia
threads automatically. Pass `ExecutionOptions(threading=:serial)` to
force serial execution for one call or use `set_threading!(false)` to set
the process-wide default.

```jldoctest native
julia> x = nodes(ChebyshevGrid{2}(), 5);

julia> y = similar(x);

julia> evaluate!(y, f, x; execution=ExecutionOptions(threading=:serial)) ≈ x.^2
true

julia> x, w = quadrature(LegendreGrid((0.0, 1.0)), 4);

julia> sum(w .* f.(x)) ≈ 1/3
true
```

`ChebyshevGrid{1}` gives first-kind nodes and `JacobiGrid(α, β)` gives
Gauss–Jacobi quadrature. See the [native API reference](api.md#Native-API)
for grid and workspace options.

## Solve a boundary value problem

Pass an operator that acts on the unknown function. Set a boundary condition
and solve with backslash. Here the exact solution is `1 - x^2`.

```julia
N = chebop(u -> diff(u, 2), [-1, 1], "dirichlet")
u = N \ (-2)
u(0.25)
```

For graphics, add CairoMakie to your environment and follow the
[plotting guide](guide/plotting.md).

## Threaded Julia sessions

With OpenBLAS, workloads that make many small matrix calls, such as
piecewise quasimatrix SVD, can run faster with one BLAS thread. Start Julia
with `OPENBLAS_NUM_THREADS=1 julia --threads=auto` to keep Julia's worker
threads available. In an existing session, use `LinearAlgebra.BLAS.set_num_threads(1)`
after loading `LinearAlgebra`.
