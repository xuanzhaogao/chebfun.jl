# Types of the plotting component.

mutable struct _ChebAxes <: ChebAxes
    children::Vector{MStruct}
    props::MStruct
    output::Any
end

"""
    ChebAxes()

A minimal model of a MATLAB axes, used by the Chebfun plotting functions to
record *what MATLAB would draw*, without a plotting backend.

* `ax.children`: the graphics objects in creation order (MATLAB lists axes
  children newest first).  Each is an `MStruct` with MATLAB property names:
  `Type` (`"line"`, `"surface"`, `"patch"`, `"contour"`, `"text"`,
  `"arrowshape"`), `XData`, `YData`, `ZData`, `Color`, `LineStyle`,
  `LineWidth`, `Marker`, `MarkerSize`, `MarkerFaceColor`, `FaceColor`, ...
  Colours are RGB vectors (`[r, g, b]`) or strings (`"none"`, `"flat"`,
  `"interp"`, `"auto"`).
* `ax.props`: axes properties (`XLim`, `YLim`, `XLimMode`, `YLimMode`,
  `XScale`, `YScale`, `Title`, `XLabel`, `YLabel`, `XGrid`, `NextPlot`,
  `View`, ...).  Use `get(ax, "ylim")` for MATLAB semantics (limits in
  `"auto"` mode are computed from the data).
* `ax.output`: the MATLAB outputs (`varargout`) of the last plotting call
  made on `ax`, e.g. `(h1, h2, h3, h4, hDummy)` for `plot`.  Handles are the
  same `MStruct`s as in `ax.children`, so modifying them modifies the plot.

Every Chebfun plotting data function (`Chebfun.plot`, `plot3`,
`plotcoeffs`, `surf`, `waterfall`, ...) takes an optional first argument
`ax::ChebAxes` (like MATLAB's current axes `gca`; `hold(ax, true)` keeps
previous children, as `hold on`) and returns the axes.  With Plots.jl
loaded, `plot(ax)` renders it, and `plot(f, args...)` for a CHEBFUN `f` is a
recipe for `plot(Chebfun.plot(f, args...))`.
"""
ChebAxes(children, props, output) = _ChebAxes(children, props, output)
