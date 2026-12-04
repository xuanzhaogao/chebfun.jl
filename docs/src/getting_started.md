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
