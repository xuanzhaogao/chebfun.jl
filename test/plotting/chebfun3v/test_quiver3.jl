# Port of tests/chebfun3v/test_quiver3.m
using Chebfun, Test, LinearAlgebra
include("../setup.jl")

@testset "chebfun3v/quiver3" begin
    # Check that quiver3 draws the field and leaves hold off.
    F = chebfun3v((x, y, z) -> x, (x, y, z) -> y, (x, y, z) -> z)
    pass = try
        xx, yy, zz, v1, v2, v3 = quiver3Data(F)
        size(xx) == (7, 7, 7) && size(v1) == (7, 7, 7)
    catch
        false
    end
    @test pass
    ax = ChebAxes()
    hold(ax, false)
    @test quiver3(ax, F) === ax && !ishold(ax)
    @test quiver3(F).axis isa CairoMakie.Axis3

    empty_field = chebfun3v()
    ax = quiver3(ChebAxes(), empty_field)
    @test only(ax.output).Type == "quiver" && isempty(only(ax.output).XData)
    @test quiver3(empty_field).axis isa CairoMakie.Axis3
    result = CairoMakie.arrows3d(empty_field)
    @test result.plot isa CairoMakie.Arrows3D
    @test isempty(result.plot[1][]) && isempty(result.plot[2][])
end
