# Files of the plotting component: the MATLAB plotting functions of Chebfun as
# data functions (recording what MATLAB draws in a `ChebAxes`, see types.jl
# and graphics.jl) plus RecipesBase recipes (recipes.jl) so that
# `using Plots; plot(f)` works.
include("graphics.jl")
include("parsePlotStyle.jl")
include("plotData.jl")
include("plot.jl")

export ChebAxes, hold, ishold, plot3, loglog, semilogx, semilogy
