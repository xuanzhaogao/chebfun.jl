# Plotting with Makie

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

## Inspect graphics and use an existing Makie axis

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

See [Graphics and GUI](../matlab_differences.md#Graphics-and-GUI) for
return values and differences from MATLAB's renderer.
