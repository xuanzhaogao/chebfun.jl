# Port of tests/diskfun/test_plotting.m
using Chebfun, Test
include("../setup.jl")
using Chebfun: mpower, plot, contour, contourf
using .ChebfunPlotsExt: RecipesBase
@testset "diskfun/plotting" begin
    f = diskfun((t, r) -> mpower(r, 3) * sin(3 * t) + cos(4 * r^2), "polar")
    ax = ChebAxes()
    hold(ax, false)
    @test !ishold(plot(ax, f)) && !ishold(surf(ax, f)) && !ishold(contour(ax, f))
    ax = plot(f)
    @test [get(ax, "xlim"); get(ax, "ylim")] == [-1, 1, -1, 1]
    ax = contour(f)
    @test [get(ax, "xlim"); get(ax, "ylim")] == [-1, 1, -1, 1]

    ax = plot(f, ".-")
    _, pivots, cols, rows = ax.children
    @test pivots.Marker == "." && pivots.LineStyle == "none"
    @test cols.LineStyle == rows.LineStyle == "-"
    ncircle = length(rows.XData)
    hold(ax, true)
    plot(ax, f, ".-")
    @test ishold(ax) && length(ax.children) == 7
    @test length(ax.children[end].XData) < ncircle

    ax = contour(f, [0, 0], "k-")
    h = only(ax.output)
    @test h.Type == "contour" && h.LevelList == [0.0]
    @test h.LineStyle == "-" && h.LineColor == [0, 0, 0]

    # Check the series emitted by the public recipes, including the surface
    # and filled bands in plan view and the contour geometry in 3D.
    recipes(obj) = RecipesBase.apply_recipe(Dict{Symbol,Any}(), obj)
    top = only(recipes(f))
    @test any(r -> r.plotattributes[:seriestype] == :shape, recipes(only(top.args)))
    @test any(r -> r.plotattributes[:seriestype] == :surface, recipes(surf(f)))
    @test any(r -> r.plotattributes[:seriestype] == :path &&
                  any(isnan, r.args[1]), recipes(ax))
    @test any(r -> r.plotattributes[:seriestype] == :shape, recipes(contourf(f, 4)))
    @test any(r -> r.plotattributes[:seriestype] == :path3d, recipes(contour3(f, 4)))

    flinear = diskfun((x, y) -> x)
    for (draw, nfaces) in ((contour, 1), (contourf, 2))
        held = plot(flinear)
        surface = only(held.output)
        hold(held, true)
        draw(held, flinear, [0.3, 0.3])
        @test surface in held.children && only(held.output) in held.children
        series = recipes(held)
        @test count(r -> r.plotattributes[:seriestype] == :shape, series) == nfaces
        @test any(r -> r.plotattributes[:seriestype] == :path && any(isnan, r.args[1]), series)
    end

    ax = contourf(flinear, 5)
    h = only(ax.output)
    @test h.LevelList == [-1; only(contour(flinear, 5).output).LevelList]
    band = only(filter(r -> r.plotattributes[:seriestype] == :shape, recipes(ax)))
    @test minimum(filter(isfinite, band.args[1])) == -1
    @test minimum(band.plotattributes[:fill_z]) == -1
    ax = contourf(flinear, [0.3, 0.3])
    band = only(filter(r -> r.plotattributes[:seriestype] == :shape, recipes(ax)))
    @test minimum(filter(isfinite, band.args[1])) ≈ 0.3

    colors = zeros(200, 200)
    ax = surf(flinear, "CData", colors)
    surface = only(ax.output)
    series = only(filter(r -> r.plotattributes[:seriestype] == :surface, recipes(ax)))
    @test series.args[3] == surface.ZData && !iszero(series.args[3])
    @test get(series.plotattributes, :fill_z, nothing) == colors
    @test get(series.plotattributes, :clims, nothing) == (-1.0, 1.0)
    ChebfunPlotsExt._axset!(ax, "CLim", [-4, 8])
    series = only(filter(r -> r.plotattributes[:seriestype] == :surface, recipes(ax)))
    @test get(series.plotattributes, :clims, nothing) == (-4.0, 8.0)

    rgb = zeros(200, 200, 3)
    rgb[:, :, 2:3] .= 1
    ax = plot(flinear, "CData", rgb, "AlphaDataMapping", "none")
    surface = only(ax.output)
    @test surface.CData == rgb && surface.AlphaDataMapping == "none"
    @test get(ax, "CLim") == [0, 1]
    series = only(recipes(ax))
    @test series.plotattributes[:seriestype] == :shape
    @test all(==("#00ffff"), series.plotattributes[:fillcolor])

    @test get(plot(diskfun(), "zebra"), "CLim") == [-1, 1]
    @test get(plot(diskfun(0), "zebra"), "CLim") == [-1, 1]
    @test get(plot(diskfun(2), "zebra"), "CLim") == [-3, 3]
    zebra = only(filter(r -> r.plotattributes[:seriestype] == :shape, recipes(plot(f, "zebra"))))
    @test Set(zebra.plotattributes[:fillcolor]) == Set(("#000000", "#ffffff"))
    ax = surf(diskfun(5))
    hold(ax, true)
    @test get(plot(ax, f, "zebra"), "CLim") == [-5, 5]
    ChebfunPlotsExt._axset!(ax, "CLim", [-4, 8])
    @test get(plot(ax, f, "zebra"), "CLim") == [-8, 8]
    hold(ax, false)
    @test get(plot(ax, diskfun(0), "zebra"), "CLim") == [-1, 1]
    ax = contour(20 * f, [-4, 10])
    hold(ax, true)
    @test get(plot(ax, f, "zebra"), "CLim") == [-10, 10]
    ax = surf(diskfun(5), "Visible", "off")
    hold(ax, true)
    @test get(plot(ax, diskfun(0), "zebra"), "CLim") == [-1, 1]
end
