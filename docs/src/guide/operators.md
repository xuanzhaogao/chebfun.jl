# ODEs and operators

A `ChebOp` describes a differential operator, its domain, and boundary
conditions. Supply a callback `u -> …` or `(x, u) -> …`, or use several
unknowns for a system. Apply the operator with `N(u)` and solve with
`N \ rhs`. Set `N.lbc` and `N.rbc` to prescribe endpoint conditions
separately, or set `N.bc` to specify conditions such as `"periodic"`.

```julia
using Chebfun

N = chebop((x, u) -> diff(u, 2) - x .* u, [-1, 1])
N.lbc = 0
N.rbc = 1
u = N \ 0
u(0.0)
```

`linearize(N, u)` forms the linearization at `u`. A `LinOp` stores
linear operator blocks and constraints. Use `linop` to construct a linear
operator directly, or obtain one from a `ChebOp` through `linearize`.
`cheboppref()` supplies preferences for the boundary value solvers and
their value-space or coefficient-space discretizations.

## Initial value problems

Use a callback `(t, y) -> rhs` with `ode45`, `ode78`, or `ode89` for
explicit Runge–Kutta integration. `ode113` is a variable-order Adams
solver. `ode15s` is for stiff problems. Set tolerances with `odeset`; use
`deval` for dense evaluation of the returned numerical solution. The
corresponding `chebfun_ode45`, `chebfun_ode78`, `chebfun_ode89`,
`chebfun_ode113`, and `chebfun_ode15s` wrappers construct continuous
ChebFun solutions.

```julia
rhs = (t, y) -> -y
opts = odeset("RelTol", 1e-8, "AbsTol", 1e-10)
sol = ode78(rhs, [0.0, 2.0], 1.0, opts)
deval(sol, 0.5)
y = chebfun_ode89(rhs, [0.0, 2.0], 1.0, opts)
y(0.5)
```

`bvp4c` and `bvp5c` also accept the MATLAB-style first-order system and
boundary residual interfaces. Use `bvpinit` to build an initial guess.
