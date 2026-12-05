# Usage

The snippets within each section can be run in sequence. See
[installation](index.md#Installation) and
[MATLAB calling conventions](matlab_differences.md).

## Functions on intervals

Pass a scalar callback and a domain to `chebfun`. It samples the callback
to choose the representation length. Call the result at a point or at
a vector of points.

```julia
using Chebfun

f = chebfun(x -> sin(3x), [0, 2])
f(0.5)
f([0, 0.5, 1.0])
roots(f)
sum(f)         # Integral over [0, 2]
diff(f)(0.5)   # Derivative at x = 0.5
```

The default interval is `[-1, 1]`. Supply a domain vector with endpoints
and any known breakpoints, use `"splitting", "on"` to locate breaks
adaptively, or use `"trig"` for a periodic function.

```julia
using Chebfun, LinearAlgebra

x = chebfun(identity, [-1, 1])
f = exp(x) .* (x.^2 - 0.25)
g = chebfun(t -> abs(t), [-1, 0, 1])
p = chebfun(t -> cos(t) + sin(2t), [0, 2pi], "trig")

roots(f)
sum(f)
diff(f, 2)
cumsum(f)
```

Use dotted operators for pointwise multiplication, division, and powers.
Elementary functions such as `exp(f)` compose with the chebfun. `sum(f)`
integrates on its domain, `cumsum(f)` gives an antiderivative anchored at
the left endpoint, and `restrict(f, [a, b])` selects a smaller interval.
`roots(f)` finds real roots on the domain and `roots(f, "all")` requests
complex roots where supported.

Each callback can return several values per point to construct an
array-valued chebfun. A quasimatrix can also hold separate ChebFun columns.
Use standard LinearAlgebra functions to work with these continuous columns.

```julia
A = hcat(chebfun(1), x, x.^2)
Q, R = qr(A; nargout=2)
svdvals(A)
c = A \ f
```

### Polynomial and rational approximation

- `minimax` computes best uniform polynomial or rational approximants.
  `remez` is the deprecated interface to the same routine.
- `cf` computes a Carathéodory–Fejér approximant to a chebfun.
- `aaa` computes an adaptive barycentric rational approximant from a
  function or samples. `aaatrig` is the periodic counterpart.
- `ratinterp` computes a rational interpolant or a least-squares rational
  fit at supplied nodes. `trigratinterp` handles periodic data.

```julia
f = chebfun(exp)
p_best = minimax(f, 4)
p_cf, q_cf, r_cf, err_cf = cf(f, 3, 2; nargout=4)
r_aaa = aaa(f)
r_interp = ratinterp(f, 3, 2)
(r_aaa(0.25), r_interp(0.25))
```

## ODEs and operators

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

Use `eigs(N, k, target)` to find selected eigenvalues of a linear operator.
Request `nargout=2` to obtain the eigenfunctions and a diagonal matrix of
eigenvalues. [Dirichlet eigenfunctions](examples.md#Dirichlet-eigenfunctions).

### Initial value problems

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

See the [boundary-value example](examples.md#Boundary-value-problem) for a
problem with an exact solution.

## Functions in 2D and 3D

`chebfun2` approximates a function on a rectangle as a low-rank sum of
separable functions. Its domain is `[xmin, xmax, ymin, ymax]`, defaulting
to the square `[-1, 1]^2`. Use `chebfun2v` for a vector field.
`sum2` integrates over the rectangle, `gradient` gives a vector field, and
`diff(f, k, dim)` differentiates along a selected coordinate.

```julia
using Chebfun

f2 = chebfun2((x, y) -> exp(x * y), [-1, 1, 0, 2])
v2 = chebfun2v((x, y) -> -y, (x, y) -> x)
f2(0.5, 1.0)
sum2(f2)
gradient(f2)
```

`chebop2` constructs a linear PDE operator on a rectangle. Supply a
callback such as `u -> lap(u)`, set the boundary conditions on the required
edges, and solve with `N \ rhs`.

`chebfun3` approximates functions on boxes using a low-rank Tucker
representation. `chebfun3t` stores a full tensor of coefficients and
`chebfun3v` combines components into a vector field. A box domain has six
entries `[xmin, xmax, ymin, ymax, zmin, zmax]`.

```julia
f3 = chebfun3((x, y, z) -> x^2 + y^2 + z^2)
t3 = chebfun3t((x, y, z) -> x * y * z)
v3 = chebfun3v((x, y, z) -> x, (x, y, z) -> y, (x, y, z) -> z)
f3(0.2, 0.3, 0.4)
sum3(f3)
```

Use `chebfun3(op, domain, "classic")` to select the slice-Tucker
constructor. Its `"fiberDim"` option controls the initial fiber direction.

## Sphere, disk, and ball

`spherefun`, `diskfun`, and `ballfun` represent scalar functions on the
unit sphere, disk, and ball. Their vector-valued counterparts are
`spherefunv`, `diskfunv`, and `ballfunv`. The objects support calculus
in their respective geometries, including gradients, Laplacians, and
geometric integrals.

```julia
using Chebfun

s = spherefun((x, y, z) -> z)
d = diskfun((x, y) -> x^2 + y^2)
b = ballfun((x, y, z) -> x^2 + y^2 + z^2)

s(0.0, 0.0, 1.0)
d(0.25, 0.5)
b(0.25, 0.5, 0.0)
sum2(s)
sum2(d)
sum3(b)
```

A sphere callback can also take longitude and colatitude as its two
arguments. Evaluation can use either `s(longitude, colatitude)` or Cartesian
coordinates on the sphere. Disk and ball constructors accept the
`"polar"` or `"spherical"` option, respectively, for callbacks written
in intrinsic coordinates. Inspect the constructor signatures for argument
order before reusing a coordinate callback.

The sphere and disk have dedicated Poisson and Helmholtz solvers. The ball
has a Helmholtz solver. See the [API reference](api/geometries.md) for their
boundary data and parameters.

## Time-dependent PDEs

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

## The cheb module

The exported submodule `cheb` corresponds to MATLAB's `+cheb` package.
Use qualified names such as `cheb.gallery("sinefun1")`. Related galleries
include `cheb.gallerytrig`, `cheb.gallery2`, `cheb.gallery3`,
`cheb.gallerysphere`, `cheb.gallerydisk`, and `cheb.galleryball`.

Coordinate helpers construct Chebfun objects directly. Destructure the tuple
from `cheb.xy` or `cheb.xyz` into separate Julia variables.

```julia
using Chebfun

t = cheb.x()
x, y = cheb.xy()
f = x.^2 + y.^2
sample = cheb.gallery("sinefun1")
f(0.3, 0.4)
```

The submodule also includes `cheb.bernoulli`, `cheb.bspline`, and
`cheb.revolution`. Use Julia help mode on a qualified name to inspect
the options.

## Points, quadrature, and transforms

`chebpts` returns Chebyshev points. Request `nargout=2` to obtain
quadrature weights, or `nargout=4` for barycentric weights and angles too.
`legpts`, `jacpts`, `lobpts`, `radaupts`, `hermpts`, `lagpts`, and
`ultrapts` provide grids for other quadrature rules. Use `trigpts` for a
periodic grid and `chebpts2` or `chebpts3` for tensor grids.

```julia
using Chebfun, LinearAlgebra

x, w = chebpts(32, [0, 1]; nargout=2)
dot(w, exp.(x))   # Clenshaw–Curtis quadrature on [0, 1]
diffmat(32)
```

Use `bary` or `barymat` for barycentric interpolation.
`chebcoeffs2chebvals` and `chebvals2chebcoeffs` convert between
Chebyshev coefficients and values. `cheb2leg`, `leg2cheb`, and
`jac2jac` convert coefficient bases. The static MATLAB transforms have
qualified names such as `chebfun_dct`, `chebfun_idct`, `chebfun_dst`,
and `chebfun_nufft`.

```julia
grid = chebpts(17)
coeffs = chebvals2chebcoeffs(cos.(grid))
chebcoeffs2chebvals(coeffs)
```

## Native typed API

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
Gauss–Jacobi quadrature. See the [native API reference](api/core.md#Native-API)
for grid and workspace options.

## Threading control

With OpenBLAS, workloads that make many small matrix calls, such as
piecewise quasimatrix SVD, can run faster with one BLAS thread. Start Julia
with `OPENBLAS_NUM_THREADS=1 julia --threads=auto` to keep Julia's worker
threads available. In an existing session, use `LinearAlgebra.BLAS.set_num_threads(1)`
after loading `LinearAlgebra`.

## Plotting with Makie

Install a Makie backend such as CairoMakie with `Pkg.add("CairoMakie")`.
Loading the backend and Chebfun activates `ChebfunMakieExt`. CairoMakie
can write images and vector graphics on a machine without a display.
The extension supports Makie 0.24.12 and later in the 0.24 series,
with CairoMakie 0.15.12 and later in the 0.15 series.
[Makie backend guide](https://docs.makie.org/stable/explanations/backends/backends).

```julia
using Chebfun
import CairoMakie as CM

f = chebfun(x -> sin(5x))
fig, ax, curve = CM.lines(f; color = :darkorange, linewidth = 2)
CM.lines!(ax, chebfun(cos); color = :steelblue)
CM.save("curves.png", fig)

curves = CM.plot(chebfun(x -> [sin(x), cos(x)]); label = "f")
CM.axislegend(curves.axis)  # one entry per column

# MATLAB LineSpec and name-value arguments
styled = Chebfun.plot(f, "r--", "LineWidth", 2)
coeffs = plotcoeffs(f)  # coeffs.axis.yscale[] === log10

g = chebfun2((x, y) -> exp(-(x^2 + y^2)))
CM.surface(g)
CM.contour(g; levels = [0.25, 0.5, 0.75])
Chebfun.contour(g, [0.25, 0.5, 0.75], "k--", "ShowText", "on")

s = spherefun((x, y, z) -> z)
CM.surface(s)  # on the sphere, colored by the values of s
Chebfun.surf(s, "projection", "hammer", "grid", "g-")

v = chebfun3((x, y, z) -> x + y*z)
Chebfun.slice(v, 0.1, 0.2, 0.3)
```

Use qualified names for plotting functions shared by Chebfun and Makie.
The single-axis Chebfun calls return a Makie `FigureAxisPlot`, which can
be destructured as `fig, ax, p`. Calls that make several subplots return
a `Figure`.

| MATLAB-style Chebfun call | Makie entry point or drawing primitives |
| --- | --- |
| `plot(f)` for a ChebFun or quasimatrix, `plot3(f, g, h)`, `comet`, `comet3` | `Makie.plot(f)` combines `lines!` and `scatter!`. `Makie.lines(f)` draws the sampled curves as a single line plot. |
| `semilogx`, `semilogy`, `loglog`, `plotcoeffs`, `pivotplot` | `lines!` and `scatter!` on an `Axis` with the corresponding logarithmic scale. |
| `plotcoeffs2` | Stems drawn with `lines!` and `scatter!` on an `Axis3` with logarithmic height and magnitude tick labels. |
| `surf`, `surface`, `mesh`, `surfc` | `surface!` or `mesh!` for faces, with `lines!` for edges and contour overlays. Use `Makie.surface(f)` for direct surface plots of ChebFun2, ChebFun2v, SphereFun, DiskFun, and BallFun objects. |
| `waterfall` | For a ChebFun2, `mesh!` fills the sampled cross-sections at fixed y, and `lines!` draws their outlines. A LineSpec selects pivot plots. |
| `contour`, `contour3`, `contourf` | Chebfun draws its contour paths with `lines!` and filled bands with `poly!` or `mesh!`. `Makie.contour(f)` on a ChebFun2 uses Makie's levels and grid contour algorithm. |
| `quiver`, `quiver3`, `arrowplot` | `lines!` and `scatter!` retain the MATLAB quiver scaling, open heads, and base markers. `arrowplot` uses `arrows2d!` for its arrowheads. `Makie.plot(F)` plots Chebfun vector fields. |
| `plot` on ChebFun3, `slice`, `scan`, `isosurface`, `coreplot` | Domain boundaries and slices use `surface!`, isosurfaces use `mesh!`, and core coefficients use `scatter!`. Use `Makie.surface(f)` for the three default ChebFun3 slices. |
| `phaseplot`, `fillplot`, `plotregion`, `spy` | `heatmap!` for phase coloring on a rectangular grid, `poly!` for patches, and `lines!` or `scatter!` for outlines and points. |

### Inspect graphics and use an existing Makie axis

Pass an explicit `ChebAxes` to get the recorded graphics. Its
`children`, `props`, and `output` hold the sampled objects, axes
properties, and MATLAB-style handles. `hold(data, true)` lets subsequent
calls append to those children. Render the recorded state with
`Makie.plot(data)` or place it on an existing axis with
`Makie.plot!(axis, data)`.

```julia
data = ChebAxes()
Chebfun.plot(data, f, "r--")
hold(data, true)
Chebfun.plot(data, chebfun(cos), "b-")
x = data.output[1][1].XData

fig = CM.Figure()
ax = CM.Axis(fig[1, 1]; xlabel = "x")
CM.plot!(ax, data)
CM.save("overlay.png", fig)
```

Makie renders a snapshot of the recorded graphics. Replacing the Chebfun
value in `Makie.plot(observable)` resamples the plot. An existing Makie axis
keeps its own limits and scales. For mapped surfaces (`ChebFun2v`,
`ChebFun3`, `SphereFun`, `DiskFun`, and `BallFun`), the composite recipe
accepts `color`, `colormap`, `colorrange`, `linewidth`, and `linestyle`.
Use `figure` and `axis` to set figure and axis attributes at construction.
The native surface keywords, including `shading`, are available for
`Makie.surface(::ChebFun2)`.

```julia
data = Chebfun.plot(ChebAxes(), ballfun((x, y, z) -> z), "WedgeAz")
CM.plot(data; colormap = :viridis, colorrange = (-1, 1),
        figure = (; size = (600, 480)))
```

See [Graphics and GUI](matlab_differences.md#Graphics-and-GUI) for
return values and differences from MATLAB's renderer.
