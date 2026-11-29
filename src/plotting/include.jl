# Files of the plotting component: the MATLAB plotting functions of Chebfun as
# data functions (recording what MATLAB draws in a `ChebAxes`, see types.jl
# and graphics.jl) plus RecipesBase recipes (recipes.jl) so that
# `using Plots; plot(f)` works.
include("graphics.jl")
include("graphics2.jl")
include("parsePlotStyle.jl")
include("plotData.jl")
include("plot.jl")
include("techplot.jl")
include("misc.jl")
include("surf.jl")
include("toplevel.jl")
include("classes.jl")
include("recipes.jl")

# (Chebfun.plot, Chebfun.spy, Chebfun.surface, Chebfun.mesh, Chebfun.contour,
# Chebfun.contourf and Chebfun.quiver are not exported: Plots.jl / Makie export
# functions of these names.)
export ChebAxes, hold, ishold, plot3, loglog, semilogx, semilogy, plotcoeffs,
    chebpolyplot, comet, comet3, arrowplot, plotregion, chebellipseplot, surf, surfc,
    waterfall, cylinder, movie, sound, phaseplot, cheblogo, cheb2logo, scribble,
    scribble2, chebsnake, chebsnake2, chebfun_parsePlotStyle, contour3, pivotplot,
    plotcoeffs2, quiver3, slice, isosurface, scan, coreplot
