# Plotting

Install Plots with `Pkg.add("Plots")`. Loading it with Chebfun activates
the `ChebfunPlotsExt` package extension through RecipesBase and PlotUtils.

```julia
using Chebfun, Plots

f = chebfun(x -> sin(5x))
Plots.plot(f; label="sin(5x)")

ax = Chebfun.plot(f, "r--", "LineWidth", 2)
Plots.plot(ax)
Plots.plot(Chebfun.plotcoeffs(f))
```

`Chebfun.plot(f)` records sampled graphics in a `ChebAxes`. The
axes expose `children`, `props`, and `output` for inspecting the
graphics objects, axes properties, and output handles. `Plots.plot(ax)`
renders that data. Use qualified names for shared functions such as
`plot`, `surface`, `contour`, and `quiver`. Recipes can also render
the recorded data from `Chebfun.surf`, `Chebfun.contourf`, and related
methods.

The numerical package loads on its own. To work with recorded graphics
without a renderer, load RecipesBase and PlotUtils directly.
