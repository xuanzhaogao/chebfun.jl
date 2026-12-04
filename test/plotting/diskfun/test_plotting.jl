# Port of tests/diskfun/test_plotting.m
using Chebfun, Test
include("../setup.jl")
using Chebfun: mpower, plot, contour, contourf
@testset "diskfun/plotting" begin
    f = diskfun((t, r) -> mpower(r, 3) * sin(3 * t) + cos(4 * r^2), "polar")
    ax = ChebAxes()
    hold(ax, false)
    @test !ishold(plot(ax, f)) && !ishold(surf(ax, f)) && !ishold(contour(ax, f))
    ax = plot(ChebAxes(), f)
    @test [get(ax, "xlim"); get(ax, "ylim")] == [-1, 1, -1, 1]
    ax = contour(ChebAxes(), f)
    @test [get(ax, "xlim"); get(ax, "ylim")] == [-1, 1, -1, 1]

    ax = plot(ChebAxes(), f, ".-")
    _, pivots, cols, rows = ax.children
    @test pivots.Marker == "." && pivots.LineStyle == "none"
    @test cols.LineStyle == rows.LineStyle == "-"
    ncircle = length(rows.XData)
    hold(ax, true)
    plot(ax, f, ".-")
    @test ishold(ax) && length(ax.children) == 7
    @test length(ax.children[end].XData) < ncircle

    ax = contour(ChebAxes(), f, [0, 0], "k-")
    h = only(ax.output)
    @test h.Type == "contour" && h.LevelList == [0.0]
    @test h.LineStyle == "-" && h.LineColor == [0, 0, 0]

    # Check the series emitted by the public recipes, including the surface
    # and filled bands in plan view and the contour geometry in 3D.
    layers = ChebfunMakieExt._makie_alllayers
    @test any(p -> p isa CairoMakie.Poly, rendered_plots(CairoMakie.plot(f)))
    @test any(r -> r.draw! === CairoMakie.surface!, layers(surf(ChebAxes(), f)))
    @test any(r -> r.draw! === CairoMakie.lines! &&
                  any(isnan, r.args[1]), layers(ax))
    @test any(r -> r.draw! === CairoMakie.poly!, layers(contourf(ChebAxes(), f, 4)))
    @test any(r -> r.draw! === CairoMakie.lines! && length(r.args) == 3, layers(contour3(ChebAxes(), f, 4)))

    flinear = diskfun((x, y) -> x)
    numeric_color = fill(0.4, 12, 12)
    result = CairoMakie.plot(flinear, "numpts", 12; color = numeric_color, colorrange = (-1, 1))
    faces = only(filter(p -> p isa CairoMakie.Poly, rendered_plots(result)))
    @test length(unique(faces.color[])) == 1
    result = CairoMakie.surface(flinear, "numpts", 12, "edgecolor", "k";
                                linewidth = 10, linestyle = :dash)
    edges = only(filter(p -> p isa CairoMakie.Lines, rendered_plots(result)))
    @test edges.linewidth[] == 10
    @test CairoMakie.Makie.to_linestyle(edges.linestyle[]).value ==
          CairoMakie.Makie.to_linestyle(:dash).value
    for (draw, nfaces) in ((contour, 1), (contourf, 2))
        held = plot(ChebAxes(), flinear)
        surface = only(held.output)
        hold(held, true)
        draw(held, flinear, [0.3, 0.3])
        @test surface in held.children && only(held.output) in held.children
        series = layers(held)
        @test count(r -> r.draw! === CairoMakie.poly!, series) == nfaces
        @test any(r -> r.draw! === CairoMakie.lines! && any(isnan, r.args[1]), series)
    end

    ax = contourf(ChebAxes(), flinear, 5)
    h = only(ax.output)
    @test h.LevelList == [-1; only(contour(ChebAxes(), flinear, 5).output).LevelList]
    band = only(filter(r -> r.draw! === CairoMakie.poly!, layers(ax)))
    @test minimum(p -> p[1], Iterators.flatten(band.args[1])) == -1
    @test minimum(ChebfunMakieExt._makie_gridfaces(h.XData, h.YData, h.ZData, h.LevelList)[3]) == -1
    ax = contourf(ChebAxes(), flinear, [0.3, 0.3])
    band = only(filter(r -> r.draw! === CairoMakie.poly!, layers(ax)))
    @test minimum(p -> p[1], Iterators.flatten(band.args[1])) ≈ 0.3

    colors = zeros(200, 200)
    ax = surf(ChebAxes(), flinear, "CData", colors)
    surface = only(ax.output)
    series = only(filter(r -> r.draw! === CairoMakie.surface!, layers(ax)))
    @test series.args[3] == surface.ZData && !iszero(series.args[3])
    @test get(series.attributes, :color, nothing) == colors
    @test get(series.attributes, :colorrange, nothing) == (-1.0, 1.0)
    ChebfunMakieExt._axset!(ax, "CLim", [-4, 8])
    series = only(filter(r -> r.draw! === CairoMakie.surface!, layers(ax)))
    @test get(series.attributes, :colorrange, nothing) == (-4.0, 8.0)

    rgb = zeros(200, 200, 3)
    rgb[:, :, 2:3] .= 1
    ax = plot(ChebAxes(), flinear, "CData", rgb, "AlphaDataMapping", "none")
    surface = only(ax.output)
    @test surface.CData == rgb && surface.AlphaDataMapping == "none"
    @test get(ax, "CLim") == [0, 1]
    series = only(layers(ax))
    @test series.draw! === CairoMakie.poly!
    @test all(==(CairoMakie.RGBAf(0, 1, 1, 1)), series.attributes.color)

    @test get(plot(ChebAxes(), diskfun(), "zebra"), "CLim") == [-1, 1]
    @test get(plot(ChebAxes(), diskfun(0), "zebra"), "CLim") == [-1, 1]
    @test get(plot(ChebAxes(), diskfun(2), "zebra"), "CLim") == [-3, 3]
    zebra = only(filter(r -> r.draw! === CairoMakie.poly!, layers(plot(ChebAxes(), f, "zebra"))))
    @test Set(zebra.attributes.color) == Set((CairoMakie.RGBf(0, 0, 0), CairoMakie.RGBf(1, 1, 1)))
    ax = surf(ChebAxes(), diskfun(5))
    hold(ax, true)
    @test get(plot(ax, f, "zebra"), "CLim") == [-5, 5]
    ChebfunMakieExt._axset!(ax, "CLim", [-4, 8])
    @test get(plot(ax, f, "zebra"), "CLim") == [-8, 8]
    hold(ax, false)
    @test get(plot(ax, diskfun(0), "zebra"), "CLim") == [-1, 1]
    ax = contour(ChebAxes(), 20 * f, [-4, 10])
    hold(ax, true)
    @test get(plot(ax, f, "zebra"), "CLim") == [-10, 10]
    ax = surf(ChebAxes(), diskfun(5), "Visible", "off")
    hold(ax, true)
    @test get(plot(ax, diskfun(0), "zebra"), "CLim") == [-1, 1]
end
