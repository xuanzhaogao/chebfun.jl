# Shared plotting API bindings. The implementations live in ChebfunMakieExt.

"""Abstract type for MATLAB-style axes. Load CairoMakie.jl to construct axes."""
abstract type ChebAxes end

"""Abstract type for plotted syntax-tree data. Load CairoMakie.jl to enable plotting."""
abstract type TreeVarPlot end

for name in (
    :area, :arrowplot, :cheb2logo, :chebellipseplot, :chebfun_parsePlotStyle,
    :chebpolyplot, :chebsnake, :chebsnake2, :comet, :comet3, :contour, :contour3,
    :contour3Data, :contourData, :contourf, :coreplot, :coreplotData, :cylinder,
    :explain, :fillplot, :hold, :ishold, :isosurface, :isosurfaceData, :loglog, :mesh, :movie,
    :phaseplot, :pivotplot, :pivotplotData, :plot, :plot3, :plotData, :plotcoeffs, :plotcoeffs2,
    :plotcoeffs2Data, :plotcoeffsData, :plotregion, :plotregionData, :quiver,
    :quiver3, :quiver3Data, :quiverData, :scan, :scanData, :semilogx,
    :semilogy, :slice, :sliceData, :spherefun_plotEarth, :spy, :surf,
    :surfData, :surface, :surfaceData, :surfc, :treeVar_plotTree, :waterfall,
    :waterfallData,
)
    doc = "Load CairoMakie.jl to enable `$name`."
    @eval @doc $doc function $name end
end

const plotEarth = spherefun_plotEarth

export ChebAxes, TreeVarPlot, area, arrowplot, cheb2logo, chebellipseplot,
    chebfun_parsePlotStyle, chebpolyplot, chebsnake, chebsnake2, comet,
    comet3, contour3, contour3Data, contourData, coreplot, coreplotData, cylinder,
    explain, hold, ishold, isosurface, isosurfaceData, loglog, mesh, movie,
    phaseplot, pivotplot, pivotplotData, plot3, plotData, plotEarth, plotcoeffs, plotcoeffs2,
    plotcoeffs2Data, plotcoeffsData, plotregion, quiver3, quiver3Data, quiverData,
    scan, scanData, semilogx, semilogy, slice, sliceData,
    spherefun_plotEarth, surf, surfData, surfaceData, surfc,
    treeVar_plotTree, waterfall, waterfallData
