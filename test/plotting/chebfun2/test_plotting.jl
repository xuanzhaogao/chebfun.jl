using Chebfun, Test, LinearAlgebra, Random
include("../setup.jl")
using Chebfun: linspace, _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_plotting.m.
@testset "chebfun2/plotting" begin
    f = chebfun2((x, y) -> exp(cos(10 * x * y)))
    pass = true
    try
        plotData(f)
        surfData(f)
        contourData(f)
        waterfallData(f)
        surfData(f)
    catch
        pass = false
    end
    @test pass
    ax = ChebAxes()
    hold(ax, false)
    for draw in (Chebfun.plot, surf, Chebfun.contour, waterfall, surf)
        @test draw(ax, f) === ax && !ishold(ax)
        @test draw(f) isa CairoMakie.Makie.FigureAxisPlot
    end
    # rank-1 and off [-1 1 -1 1].
    f = chebfun2((x, y) -> x * y, [-1, 2, -1, 2])
    plotData(f)
    surfData(f)
    contourData(f)
    waterfallData(f)
    for draw in (Chebfun.plot, surf, Chebfun.contour, waterfall)
        @test draw(f) isa CairoMakie.Makie.FigureAxisPlot
    end
    @test true
    # This test comes from PrettyFunctions.m
    h = (x, y) -> 0.75 * exp(-((9x - 2)^2 + (9y - 2)^2) / 4) +
                  0.75 * exp(-((9x + 1)^2) / 49 - (9y + 1) / 10) +
                  0.5 * exp(-((9x - 7)^2 + (9y - 3)^2) / 4) -
                  0.2 * exp(-(9x - 4)^2 - (9y - 7)^2)
    H = chebfun2(h)
    waterfallData(H, "-")
    @test waterfall(H, "-") isa CairoMakie.Makie.FigureAxisPlot

    @testset "waterfall patches" begin
        f = chebfun2((x, y) -> x)
        result = waterfall(f)
        mesh = only(filter(p -> p isa CairoMakie.Mesh, rendered_plots(result)))[1][]
        points = CairoMakie.GeometryBasics.coordinates(mesh)
        faces = CairoMakie.GeometryBasics.faces(mesh)
        @test length(unique(points[first(face)][2] for face in faces)) == 200
        @test all(face -> allequal(points[i][2] for i in face), faces)
        @test minimum(last, points) == -1
        outline = only(filter(p -> p isa CairoMakie.Lines, rendered_plots(result)))[1][]
        ends = findall(p -> isnan(p[2]), outline)
        @test length(ends) == 200
        @test all(allequal(p[2] for p in outline[a+1:b-1]) for (a, b) in zip([0; ends], ends))
    end

    @testset "waterfall on an offset domain" begin
        lo, hi = 1e9, 1e9 + 1
        f = chebfun2((x, y) -> y, [lo, hi, -1, 1])
        plots = rendered_plots(waterfall(f))
        mesh = only(filter(p -> p isa CairoMakie.Mesh, plots))[1][]
        points = CairoMakie.GeometryBasics.coordinates(mesh)
        @test extrema(first, points) == (lo, hi)
        @test length(unique(first.(points))) == 200
        outline = only(filter(p -> p isa CairoMakie.Lines, plots))[1][]
        @test extrema(first, filter(p -> isfinite(p[1]), outline)) == (lo, hi)
    end

    @testset "empty native Makie plots" begin
        f = chebfun2()
        surface = CairoMakie.surface(f)
        @test surface.plot isa CairoMakie.Surface && isempty(surface.plot[3][])
        recorded = Chebfun.surface(ChebAxes(), f)
        @test only(recorded.output).Type == "surface" && isempty(only(recorded.output).ZData)
        result = Chebfun.surface(f)
        @test isempty(rendered_plots(result))
        for draw in (CairoMakie.contour, CairoMakie.contourf)
            result = draw(f)
            @test result.axis isa CairoMakie.Axis && isempty(result.plot.plots)
        end
    end
end
