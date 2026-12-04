# Plots of the CHEBFUN2, CHEBFUN2V, CHEBFUN3, CHEBFUN3V and ADCHEBFUN classes
# (the graphics parts of their MATLAB plotting methods, on top of the data
# functions of those components), and their recipes.
using Chebfun, Test, LinearAlgebra
include("setup.jl")
using Chebfun: ChebAxes

@testset "plotting/classes" begin
    # ---- CHEBFUN2 ----
    f = chebfun2((x, y) -> exp(cos(10 * x * y)))
    ax = surf(ChebAxes(), f)
    h = ax.output[1]
    @test h.Type == "surface" && size(h.ZData) == (200, 200)
    @test h.FaceColor == "interp" && h.EdgeColor == "none" && h.EdgeAlpha == 0.5
    @test get(ax, "xlim") == [-1, 1] && ax.props.View == [-37.5, 30.0]
    ax = Chebfun.plot(ChebAxes(), f)
    @test ax.output[1].Type == "surface"
    ax = Chebfun.plot(ChebAxes(), f, ".-r")
    @test ax.children[1].Type == "rectangle" && ax.output[1][1].Marker == "."
    @test ax.output[1][1].Color == [1.0, 0.0, 0.0]
    @test length(ax.output[1][1].XData) == length(f)
    ax = Chebfun.plot(ChebAxes(), f, "zebra")
    @test ax.props.Colormap == [0 0 0; 1 1 1]
    ax = Chebfun.plot(ChebAxes(), chebfun2((x, y) -> exp(im * (x + y))))
    @test ax.props.View == [0.0, 90.0] && size(ax.props.Colormap) == (600, 3)
    ax = Chebfun.contour(ChebAxes(), f)
    @test ax.output[1].Type == "contour" && !isempty(ax.output[1].LevelList)
    ax = Chebfun.contour(ChebAxes(), f, [0.5, 1.0, 2.0])
    @test ax.output[1].LevelList == [0.5, 1.0, 2.0]
    @test Chebfun.contourf(ChebAxes(), f).output[1].Fill == "on"
    @test contour3(ChebAxes(), f).output[1].ZLocation == "data"
    ax = Chebfun.contour(ChebAxes(), f, "pivots", ".k")
    @test any(c -> c.Type == "rectangle", ax.children) && ax.children[end].Type == "contour"
    ax = waterfall(ChebAxes(), f)
    @test ax.output[1].MeshStyle == "row"
    ax = waterfall(ChebAxes(), f, "-")
    @test !isempty(ax.output[1])
    ax = pivotplot(ChebAxes(), f)
    @test ax.props.YScale == "log" && ax.output[1][1].YData ≈ abs.(Chebfun.pivots(f))
    @test pivotplot(ChebAxes(), f, "loglog").props.XScale == "log"
    axs = plotcoeffs(ChebAxes(), f)
    @test length(axs) == 2 && axs[1].props.Title == "Column slices"
    ax = plotcoeffs2(ChebAxes(), f)
    @test ax.output[1].Type == "stem" && ax.props.ZScale == "log"
    ax = Chebfun.surface(ChebAxes(), f)
    @test length(ax.output) == 2 && ax.props.View == [0.0, 90.0]
    g = chebfun2((x, y) -> y)
    ax = Chebfun.quiver(ChebAxes(), f, g)
    q = ax.output[1]
    @test q.Type == "quiver" && size(q.UData) == (10, 10)
    F = vcat(chebfun2((x, y) -> x), chebfun2((x, y) -> y), chebfun2((x, y) -> x * y))
    ax = surf(ChebAxes(), F)
    @test size(ax.output[1].ZData) == (200, 200)
    ax = quiver3(ChebAxes(), F)
    @test ax.output[1].Type == "quiver" && !isempty(ax.output[1].WData)

    # ---- CHEBFUN3 ----
    f3 = chebfun3((x, y, z) -> exp(x + y * z))
    ax = slice(ChebAxes(), f3, 0.1, 0.2, 0.3)
    @test length(ax.output[1]) == 3 && all(h -> h.FaceColor == "interp", ax.output[1])
    @test all(ax.output[1][3].ZData .== 0.3)
    # (MATLAB's slice interpolates linearly between the grid planes.)
    @test maximum(abs.(ax.output[1][3].CData .- exp.(ax.output[1][3].XData .+
                                                     ax.output[1][3].YData .* 0.3))) < 1e-2
    ax = Chebfun.plot(ChebAxes(), f3)
    @test length(ax.output[1]) == 6
    ax = isosurface(ChebAxes(), f3, "noslider")
    @test length(ax.output[1]) == 3 && ax.props.Title == "Three level surfaces"
    frames = scan(ChebAxes(), f3)
    @test length(frames) == 9
    for state in (false, true)
        ax = hold(ChebAxes(), state)
        @test only(scan(ax, f3, 2, "hold")) === ax
        @test length(ax.children) == 3
        @test ishold(ax) == state
        slice(ax, f3, [], 0, [])
        @test length(ax.children) == (state ? 4 : 1)
    end
    axs = surf(ChebAxes(), f3)
    @test length(axs) == 3
    ax = coreplot(ChebAxes(), f3)
    @test ax.output[1].Type == "scatter"
    axs = plotcoeffs(ChebAxes(), f3)
    @test length(axs) == 3 && axs[2].props.Title == "Rows"
    F3 = vcat(f3, f3, f3)
    @test quiver3(ChebAxes(), F3).output[1].Type == "quiver"
    # A parametrised volume: the six faces as CHEBFUN2 surfaces.
    dom = [0, 1, 0, 2pi, pi / 4, pi / 2]
    r = chebfun3((r, t, p) -> r, dom)
    t = chebfun3((r, t, p) -> t, dom)
    p = chebfun3((r, t, p) -> p, dom)
    density = sin(10 * t) .* cos(10 * r) + 1
    ax = Chebfun.plot(ChebAxes(), r .* cos(t) .* cos(p), r .* sin(t) .* cos(p), r .* sin(p), density)
    @test length(ax.output[1]) == 6 && all(h -> h.Type == "surface", ax.output[1])

    # ---- ADCHEBFUN ----
    u = Chebfun.adchebfun(chebfun(sin))
    @test length(Chebfun.plot(ChebAxes(), u).output[1]) == 1
    @test loglog(ChebAxes(), Chebfun.adchebfun(chebfun(exp, [1, 2]))).props.XScale == "log"

    # Makie entry points and coefficient subplot layout.
    @test length(CairoMakie.plot([ChebAxes(), ChebAxes()]).content) == 2
    @test any(p -> p isa CairoMakie.Surface, rendered_plots(CairoMakie.plot(f)))
    @test CairoMakie.contour(f; levels = [1.2, 2.0]).plot isa CairoMakie.Contour
    @test CairoMakie.surface(f).plot isa CairoMakie.Surface
    @test CairoMakie.lines(chebfun(sin)).plot isa CairoMakie.Lines
    @test !isempty(rendered_plots(CairoMakie.plot(F)))
    @test length(rendered_plots(CairoMakie.plot(f3))) == 6
    @test !isempty(rendered_plots(CairoMakie.plot(u)))
    @test length(plotcoeffs(f).content) == 2
    @test !isempty(rendered_plots(CairoMakie.plot(chebmatrix(Any[chebfun(sin) chebfun(cos)]))))
end

@testset "Makie layout and public graphics" begin
    f = chebfun(exp)
    @test semilogx(f).axis.xscale[] === log10
    @test CairoMakie.lines(Chebfun.cheb2quasi(chebfun(x -> [sin(x), cos(x)]))).plot isa CairoMakie.Lines

    g = chebfun2((x, y) -> exp(-x^2 - y^2))
    @test CairoMakie.contourf(g).plot isa CairoMakie.Contourf
    @test CairoMakie.arrows2d(grad(g)).plot isa CairoMakie.Arrows2D

    fig = CairoMakie.Figure()
    s = spherefun((x, y, z) -> z)
    placed = CairoMakie.surface(fig[1, 1], s, "numpts", 20)
    @test placed.axis isa CairoMakie.Axis3
    @test placed.plot isa ChebfunMakieExt._ChebfunPlot
    mesh = only(rendered_plots(placed))
    @test mesh isa CairoMakie.Mesh
    points = CairoMakie.GeometryBasics.coordinates(mesh[1][])
    @test all(p -> isapprox(norm(p), 1), points)
    @test length(unique(mesh.color[])) > 1
    @test any(p -> p isa CairoMakie.Lines, rendered_plots(CairoMakie.contour(s; levels = [0.2])))

    f3 = chebfun3((x, y, z) -> x + y * z)
    @test length(rendered_plots(CairoMakie.surface(f3))) == 3
    @test only(rendered_plots(isosurface(f3, [0.123], "npts", 11))) isa CairoMakie.Mesh
end
