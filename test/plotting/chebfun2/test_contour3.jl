using Chebfun, Test
include("../setup.jl")
using Chebfun: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_contour3.m.
@testset "chebfun2/contour3" begin
    f = chebfun2((x, y) -> cos(x * y))
    x = collect(-1:0.1:1)
    xx, yy = meshgrid(x)
    @test Chebfun.contour3(f) isa ChebAxes
    @test Chebfun.contour3(f, 5) isa ChebAxes
    @test Chebfun.contour3(f, [0.8, 0.8]) isa ChebAxes
    @test Chebfun.contour3(f, "numpts", 100) isa ChebAxes
    @test Chebfun.contour3(f, "pivots", "r.-") isa ChebAxes
    @test Chebfun.contour3(xx, yy, f) isa ChebAxes
end
