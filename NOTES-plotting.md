# NOTES: plotting component

## Design

The methods and recipes in `ext/ChebfunPlotsExt/` activate when RecipesBase
and PlotUtils are loaded. `using Plots` loads both. `using Chebfun` alone
loads the core numerical package. Plotting methods are **data functions**
that record *what MATLAB draws* in a `ChebAxes` (a small
model of a MATLAB axes: `ax.children` are MATLAB graphics objects as
`MStruct`s with MATLAB property names -- `Type`, `XData`, `YData`, `ZData`,
`Color`, `LineStyle`, `Marker`, `LineWidth`, `MarkerSize`, `FaceColor`, ... --
and `ax.props` the axes properties `XLim`, `XLimMode`, `XScale`, `View`,
`Title`, ...).  The MATLAB outputs (graphics handles) are in `ax.output`.
RecipesBase recipes turn a `ChebAxes` into Plots series, and `plot(f, args...)`
for CHEBFUN objects (and FUN/tech objects, CHEBMATRIX, ADCHEBFUN, CHEBFUN2,
CHEBFUN2V, CHEBFUN3, CHEBFUN3V) is a recipe for `plot(Chebfun.plot(f, args...))`.

* `ext/ChebfunPlotsExt/graphics.jl`, `graphics2.jl`: emulation of the MATLAB
  built-ins that Chebfun calls (`plot`/`plot3` argument parsing and line
  splitting, LineSpecs, `set`/`get` with MATLAB's case-insensitive abbreviated
  property names, `hold`/`newplot`, ColorOrder (R2025a colours), axis limits,
  `surf`/`mesh`/`surfc`, `shading`, `fill`, `text`, `annotation('arrow')`,
  `comet`, `semilogy`, `quiver`, `contour`, `slice`, `spy`, `line`,
  `rectangle`, `stem3`, `scatter3`).  Written from the MATLAB documentation and
  checked against MATLAB R2025a outputs (no MathWorks code).
* The extension houses the Chebfun plotting methods, specialized sampling
  methods, axis and syntax-tree layouts, and RecipesBase recipes. Its
  BallFun surface recipes use PlotUtils for color mapping. The SphereFun
  coastline data and license live alongside the extension's graphics code.
* Core retains `src/chebfun2/contourc.jl` for zero-curve extraction,
  `scribble` for gallery and measurement code, and the `quantumstates`
  eigensolver. The numerical returns of `scribble2` and `cheblogo` and the
  sample vector and rate from `sound` are also available in core. The
  eigenstate plot and the `nargout=0` forms of `scribble2` and `cheblogo`
  use the extension.
* Graphics-recording methods take an optional first argument `ax::ChebAxes` (MATLAB
  `gca`; `hold(ax, true)` = `hold on`) and returns the axes, e.g.
  `ax = Chebfun.plot(f, "r--", "LineWidth", 2)`; `h1, h2, h3, h4, hd = ax.output`.
* Usage with Plots.jl: `plot(f)`, `plot(f, "-o")`, `plot(f, g)`,
  `plot(f, "interval", [a, b])`, `plot!(g)`, `plot(plotcoeffs(f))`,
  `plot(plot3(x, y, z))`, `plot(waterfall(F))`, `plot(phaseplot(z -> z^2))`,
  `plot(surf(f2))`, `@animate for ax in movie(F); plot(ax); end`.  Plots
  keyword attributes override the MATLAB-derived defaults.
* Colours in recipes: objects coloured from MATLAB's ColorOrder form groups
  (by colour index); the first legend-visible object of a group (the legend
  "dummy" line of chebfun/plot) is a primary series with an automatic Plots
  colour, the others are non-primary series in the same colour.  So
  `plot(f); plot!(g)` cycles colours like MATLAB's `hold on`, and
  `label = "f"` gives one legend entry per column.  Explicit MATLAB colours
  (`'r'`, `[.6 0 0]`, ...) are passed as hex strings.
* The plotting exports are listed in `src/plotting_api.jl`. Use
  `Chebfun.plot` for recorded axes and `Plots.plot` for rendering.
  See DESIGN.md for other names shared with backends.

## Ported

* @chebfun: area (returns the filled-area samples `(x, y)`), plot (with
  plotDeltas), plot3, plotData, plotcoeffs, arrowplot,
  chebellipseplot, comet, comet3, cylinder, fill (`Chebfun.fillplot` for
  numeric-first polygons and `Base.fill` methods for Chebfun inputs), loglog,
  mesh, movie (returns the frames), parsePlotStyle (`chebfun_parsePlotStyle`),
  plotregion, semilogx, semilogy, spy, surf, surface, surfc, waterfall, sound
  (returns `(samples, Fs)`).
* plot / plot3 / plotcoeffs of @chebtech, @trigtech, @singfun, @classicfun,
  @deltafun (on their plotData).
* Top level: chebpolyplot, phaseplot, cheblogo (`nargout=1` returns the
  chebfun), cheb2logo, scribble (complete), scribble2 (bitmap verified equal to
  MATLAB's; the CHEBFUN2 construction uses the chebfun2 component; with
  `nargout=0` the contour frames), chebsnake / chebsnake2 (interactive keyboard
  games: they throw `CHEBFUN:chebsnake:interactive`; the snake interpolation
  kernel and the Floater-Hormann weights are ported as
  `_chebsnake_snake`/`_chebsnake_fhweights`).
* After merging main (requested by the integrator): @chebmatrix plot,
  plotcoeffs, waterfall, spy, loglog, semilogx, semilogy; @adchebfun plot,
  loglog, semilogx, semilogy (forward to `f.func`); @separableApprox /
  @chebfun2 plot, surf, surface, contour, contourf, contour3, waterfall,
  pivotplot, plotcoeffs (two axes), plotcoeffs2, quiver, quiver3; @chebfun2v
  quiver, quiver3, surf; @chebfun3 plot, slice, isosurface, scan (frames),
  surf (the initial state of its GUI: three axes), coreplot, plotcoeffs (three
  axes); @chebfun3v quiver3 -- all on top of the data functions of those
  components (surfData, contourData, waterfallData, quiverData, sliceData, ...).
  Recipes for all these classes; a recipe for `Vector{ChebAxes}` (subplots).
  The extension also includes the treeVar recipes and ChebOp graphics.

## Tests

* Ported: tests/chebfun/test_{plot,plotcoeffs,plot_xylim,comet,comet3,waterfall}.m
  -> test/plotting/chebfun/, tests/misc/test_scribble.m -> test/misc/.  MATLAB's
  "does not crash" checks run the data function and the recipe
  (`RecipesBase.apply_recipe`, no backend); extra checks of the plotted data
  were added.  test_plot_xylim uses one `ChebAxes` as `gca` with `hold`.
* Flipped (integrator request): test/plotting/chebmatrix/test_{plot,plotcoeffs,waterfall}.jl
  are full ports now; only the `eigs(chebop)` item stays `@test_broken`
  (chebop component).
* test/plotting/: test_graphics (built-in emulation, LineSpecs, ColorOrder,
  hold, limits, parsePlotStyle), test_plots (all data functions and recipes
  of the 1D port), test_classes (2D/3D/AD classes).  "plotting" was added to
  `TEST_COMPONENTS` in test/runtests.jl. The plotting runner and standalone
  files share `test/plotting/setup.jl`, which uses an active extension or
  loads the two test triggers. Recipe tests use RecipesBase from the extension,
  including when Plots loads the triggers transitively. The GR render scripts
  report a skip if Plots is unavailable.
* The numerical suites cover `scribble2` and `cheblogo` in `test/misc/` and
  `sound` in `test/chebfun/`. The plotting suite covers both drawing forms.
* On Julia 1.13, cold-cache `Pkg.precompile(["Chebfun"])` took 53.47 s on
  the pre-extension baseline and 31.46 s with the extension. Dependencies
  and artifacts were already installed. The median of five interleaved
  fresh-process `@time using Chebfun` runs with warm caches was 0.559 s
  on the baseline and 0.572 s with the extension.
* MATLAB comparison (scratch harness dumping all axes children with
  `allchild` in MATLAB R2025a and comparing every property): 60 plot / plot3 /
  loglog / semilogx / semilogy cases (all calls of test_plot.m and more: deltas,
  jump lines, holds, interval, unbounded, singular, trig) match to 1e-12,
  including colours, line styles, markers and manual axis limits; 65 further
  cases (plotcoeffs, tech-level plots, comet, comet3, waterfall, surf, surfc,
  mesh, fill, spy, plotregion, arrowplot, phaseplot, cheblogo, cheb2logo, deltafun
  / singfun / trigtech plots) match except the plotcoeffs x-limit (below).
  `scribble('Chebfun 2025!')` matches MATLAB to 1e-16 (57 strokes).
* Visual check: all recipes render with Plots/GR in a scratch environment.
  With Plots 1.41.9 and GR 0.73.27, the SphereFun Hammer projection's
  exact-color pixel check counted 86 against a threshold above 100 in both
  the baseline and extension runs.

## Deviations

* Automatic axis limits (`get(ax, "ylim")` in 'auto' mode): the tight data
  range.  MATLAB R2025a uses 'tickaligned' limits (rounded to ticks in some
  cases).  Visible in plotcoeffs, whose upper x-limit is
  `max(auto xlim, n)`: ours is `n`, MATLAB's may be the next tick (e.g. 15 for
  n = 14).  No test depends on it.
* MATLAB R2025a's ColorOrderIndex bookkeeping is partly lazy; the model used
  (explicit LineSpec colours advance the index except after the index was set
  explicitly, a state that survives `newplot`) reproduces MATLAB on all
  compared chebfun cases.
* Built-ins: `comet` records the final state of the animation, `movie` returns
  the frames, `sound` returns the samples; `spy`'s default marker size is 6
  (MATLAB's depends on the figure); `annotation('arrow')` is an "arrowshape"
  object in data units; isosurfaces are recorded (volume data and level) but
  not triangulated; `contour` levels are chosen as ~10 "nice" values.
* Recipes: markers are filled (GR does not draw hollow markers reliably);
  automatic colours come from the Plots palette (see Design); `plot!` uses the
  x-limits of the last chebfun (MATLAB merges them under `hold on`); SURFC's
  contours and vertical slice planes of CHEBFUN3 are not drawn by the recipe
  (the data are recorded); 3D text is not drawn.
* MATLAB quirks kept (line by line): `parseLineStyle` skips the argument after
  a removed 'jumpline'/'deltaline' pair (so `plot(f, 'jumpline', 'none',
  'deltaline', 'r')` errors as in MATLAB); stale `newData` entries between
  argument groups of chebfun/plot; plotDeltas sets ColorOrderIndex to the
  absolute column index; chebmatrix/loglog assigns the clipped x-data to
  YData; @classicfun/plot of a constant errors (equal y-limits);
  @trigtech/plot3 errors (plotData sizes); arrowplot 'multi' with
  array-valued input uses MATLAB's row layout of `feval`.

## Extension migration outside the plotting directories

* `Project.toml`, `Manifest.toml`, and `tools/compare/Manifest.toml` record
  the weak dependencies and extension. `src/Chebfun.jl` and
  `src/plotting_api.jl` load the core plotting bindings.
* `src/chebfun/include_calculus.jl` and `src/chebfun/calculus/{fraccalc,plotData}.jl`
  move `area` and its ChebFun sampling into the extension.
  `src/chebtech/misc.jl`, `src/trigtech/misc.jl`,
  `src/classicfun/{include,bndfun,unbndfun}.jl`,
  `src/deltafun/{include,plotData}.jl`, and `src/singfun/{include,plotData}.jl`
  move the remaining `plotData` methods. `src/singfun/plot.jl` moves
  `plotregionData`. `src/toplevel/{include,scribble,scribble2,cheblogo}.jl`
  provide the numerical text and logo constructors. `src/chebfun/include_struct.jl`
  loads `src/chebfun/struct/sound.jl` for audio sampling.
* `src/chebfun/{include_struct,struct/explain}.jl` move the plotting
  diagnostic. `src/chebfun/ode/quantumstates.jl` calls the optional
  extension plot after computing the eigenstates.
* `src/ballfun/{include,misc,plotdata,plotting,recipes}.jl`,
  `src/chebfun2/{include,chebfun2v_methods,plotdata,separableApprox}.jl`,
  `src/chebfun3/{include,chebfun3t,chebfun3v,plotdata}.jl`, and
  `src/diskfun/{include,graphics,plotdata}.jl` relocate graphics, plotting
  data, and the corresponding includes and exports.
* `src/spherefun/{include,graphics,parula,plotdata,spherefun,spherefunv_methods}.jl`
  and `src/spherefun/CoastData.{bin,LICENSE}` relocate the graphics and
  accompanying data. `src/chebop/{include_ad,ad/treevar_static,chebop/display}.jl`
  move the syntax-tree layout and operator plots.
* `src/{chebtech,trigtech}/misc.jl` and `src/classicfun/classicfun.jl` move
  the analyticity-region methods. `src/linop/{linblock,linop,opdiscretization}.jl`
  move the `spy` methods and `src/linop/chebmatrix.jl` updates the source
  reference for its `spy` method.
* The following tests moved from their component directories into
  `test/plotting/`.
  - `test/ballfun/test_plotting.jl` and `test/ballfunv/test_quiver.jl`
  - `test/chebfun/test_{comet,comet3,plot,plot_xylim,plotcoeffs,waterfall}.jl`
  - `test/chebfun2/test_{contour,contour3,plotting,surf}.jl`,
    `test/chebfun2v/test_plotting.jl`, `test/chebfun3/test_plotting.jl`,
    and `test/chebfun3v/test_quiver3.jl`
  - `test/chebmatrix/test_{plot,plotcoeffs,waterfall}.jl` and
    `test/chebop/test_quiver.jl`
  - `test/diskfun/test_{contour3,plotting}.jl` and
    `test/diskfunv/test_plotting.jl`
  - `test/misc/test_explain.jl` and the plot checks from
    `test/misc/test_quantumstates.jl`
  - `test/spherefun/test_{contour3,graphics_parity,plotting}.jl`,
    `test/spherefunv/test_plotting.jl`, and `test/treeVar/test_plotTree.jl`
* `test/ballfun/render_gr.jl` and `test/spherefun/test_render_gr.jl` report
  skips when Plots is unavailable. `test/spherefun/runtests.jl` leaves its
  renderer check to the plotting runner.

## Observed differences in other components (not plotting)

* `chebfun(cot, [1, 2])` has length 22 (MATLAB 21); `chebfun(cos, [0, 6])` and
  `cos(chebfun('t', [0 6]))` have length 21 (MATLAB 32), `sin(t)` 21 (MATLAB
  22).  (Julia's `cos`/`cot` differ from MATLAB's in the last bit; pitfall 28.)
  Plots of such functions therefore differ in the number of points.
