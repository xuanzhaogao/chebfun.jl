using Chebfun, Test
include("../setup.jl")
using Chebfun: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_contour3.m.
@testset "chebfun2/contour3" begin
    f = chebfun2((x, y) -> cos(x * y))
    x = collect(-1:0.1:1)
    xx, yy = meshgrid(x)
    @test Chebfun.contour3(ChebAxes(), f) isa ChebAxes
    @test Chebfun.contour3(ChebAxes(), f, 5) isa ChebAxes
    @test Chebfun.contour3(ChebAxes(), f, [0.8, 0.8]) isa ChebAxes
    @test Chebfun.contour3(ChebAxes(), f, "numpts", 100) isa ChebAxes
    @test Chebfun.contour3(ChebAxes(), f, "pivots", "r.-") isa ChebAxes
    @test Chebfun.contour3(ChebAxes(), xx, yy, f) isa ChebAxes
end
