using Chebfun, Test
include("../setup.jl")
using Chebfun: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_contour.m.
@testset "chebfun2/contour" begin
    f = chebfun2((x, y) -> cos(x * y))
    x = collect(-1:0.1:1)
    xx, yy = meshgrid(x)
    @test Chebfun.contour(ChebAxes(), f) isa ChebAxes
    @test Chebfun.contour(ChebAxes(), f, 5) isa ChebAxes
    @test Chebfun.contour(ChebAxes(), f, [0, 0]) isa ChebAxes
    @test Chebfun.contour(ChebAxes(), f, "numpts", 100) isa ChebAxes
    @test Chebfun.contour(ChebAxes(), f, "pivots", "r.-") isa ChebAxes
    @test Chebfun.contour(ChebAxes(), xx, yy, f) isa ChebAxes
    @test Chebfun.contourf(ChebAxes(), f) isa ChebAxes
    @test Chebfun.contourf(ChebAxes(), f, 5) isa ChebAxes
    @test Chebfun.contourf(ChebAxes(), f, [0, 0]) isa ChebAxes
    @test Chebfun.contourf(ChebAxes(), f, "numpts", 100) isa ChebAxes
    @test Chebfun.contourf(ChebAxes(), f, "pivots", ".") isa ChebAxes
    @test Chebfun.contourf(ChebAxes(), xx, yy, f) isa ChebAxes
end

@testset "chebfun2/contours on a supplied grid" begin
    f = chebfun2((x, y) -> x)
    xx, yy = meshgrid([-0.5, 0.0, 0.5], [-0.75, -0.25, 0.25, 0.75])
    for (draw, fill_mode, location) in ((Chebfun.contour, "off", "zmin"),
                                        (Chebfun.contourf, "on", "zmin"),
                                        (Chebfun.contour3, "off", "data"))
        ax = ChebAxes()
        @test draw(ax, xx, yy, f, [0.25, 0.25], "LineWidth", 2) === ax
        h = only(ax.output)
        @test h.XData == xx && h.YData == yy && h.ZData == xx
        @test h.LevelList == [0.25] && h.LineWidth == 2
        @test h.Fill == fill_mode && h.ZLocation == location
    end
end

@testset "chebfun2/mapped contour samples" begin
    x, y = chebfun2((x, y) -> x), chebfun2((x, y) -> y)
    for (draw, span) in ((Chebfun.contour, 0.5), (contour3, 0.5), (Chebfun.contourf, 1.0))
        ax = draw(ChebAxes(), x / 2, y / 2, x, "LineWidth", 0.5)
        h = only(ax.output)
        @test size(h.ZData) == (200, 200)
        @test extrema(h.XData) == extrema(h.YData) == (-0.5, 0.5)
        @test extrema(h.ZData) == (-span, span)
        @test maximum(abs, h.ZData .- (2span) .* h.XData) <= 4eps()
        if draw === contour3
            series = ChebfunMakieExt._makie_layers(h, ax)
            @test !isempty(series) && all(s -> s.draw! === CairoMakie.lines! &&
                                          all(z -> isnan(z) || z in h.LevelList, s.args[3]), series)
        end
    end
end
