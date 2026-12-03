using Chebfun, Test, LinearAlgebra, Random
include("../setup.jl")
using Chebfun: linspace, _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_plotting.m (plot data only: the graphics belong
# to the plotting component).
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
    # rank-1 and off [-1 1 -1 1].
    f = chebfun2((x, y) -> x * y, [-1, 2, -1, 2])
    plotData(f)
    surfData(f)
    contourData(f)
    waterfallData(f)
    @test true
    # This test comes from PrettyFunctions.m
    h = (x, y) -> 0.75 * exp(-((9x - 2)^2 + (9y - 2)^2) / 4) +
                  0.75 * exp(-((9x + 1)^2) / 49 - (9y + 1) / 10) +
                  0.5 * exp(-((9x - 7)^2 + (9y - 3)^2) / 4) -
                  0.2 * exp(-(9x - 4)^2 - (9y - 7)^2)
    H = chebfun2(h)
    waterfallData(H, "-")
    @test true

    @testset "empty native Makie plots" begin
        f = chebfun2()
        surface = CairoMakie.surface(f)
        @test surface.plot isa CairoMakie.Surface && isempty(surface.plot[3][])
        for draw in (CairoMakie.contour, CairoMakie.contourf)
            result = draw(f)
            @test result.axis isa CairoMakie.Axis && isempty(result.plot.plots)
        end
    end
end
