# Time-dependent PDEs

`spin`, `spin2`, and `spin3` integrate stiff semilinear PDEs on periodic
intervals, rectangles, and boxes. `spinsphere` handles problems on a
sphere. Specify the domain and time span, the linear term `lin`, the
nonlinear term `nonlin`, and the initial condition `init` on the
corresponding spin operator.

The solvers discretize in space using spectral methods and advance with
a selectable time-stepping scheme. Pass the spatial resolution and time
step as the second and third arguments. Select a scheme with `"scheme"`
and use `"plot", "off"` for a numerical run.

```julia
using Chebfun

S = spinop("AC")  # Allen–Cahn example with initial data
S.tspan = [0.0, 0.04]
u = spin(S, 32, 0.01, "plot", "off", "scheme", "etdrk4")
u(0.0)
```

`spinpref`, `spinpref2`, `spinpref3`, and `spinprefsphere` hold the
options for each geometry. `spincomp` compares time-stepping schemes.
