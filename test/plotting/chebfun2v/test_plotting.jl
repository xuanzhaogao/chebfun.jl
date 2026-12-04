# Port of tests/chebfun2v/test_plotting.m
# Check that the very basic plotting commands do not crash in Chebfun2v.
using Chebfun, Test, LinearAlgebra, Random
include("../setup.jl")

@testset "chebfun2v/plotting" begin
    F = chebfun2v((x, y) -> x, (x, y) -> y)
    G = chebfun2v((x, y) -> x, (x, y) -> y, (x, y) -> y)
    pass = try
        d1 = quiverData(F)
        d2 = quiver3Data(F)
        d3 = surfData(G)
        size(d1.u) == (10, 10) && size(d2.v) == (10, 10) && size(d3.z) == (200, 200)
    catch
        false
    end
    @test pass
    ax = ChebAxes()
    hold(ax, false)
    for (draw, f) in ((Chebfun.quiver, F), (quiver3, F), (surf, G))
        @test draw(ax, f) === ax && !ishold(ax)
        @test draw(f) isa CairoMakie.Makie.FigureAxisPlot
    end
end
