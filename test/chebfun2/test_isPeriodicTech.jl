using Chebfun, Test, LinearAlgebra, Random
using Chebfun: linspace, _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_isPeriodicTech.m
@testset "chebfun2/isPeriodicTech" begin
    f = chebfun2((x, y) -> cos(pi * x))
    @test !isPeriodicTech(f)
    f = chebfun2((x, y) -> cos(pi * x), "trig")
    @test isPeriodicTech(f)
    # Test on other domain
    f = chebfun2((x, y) -> cos(x) * sin(y) + cos(3x) + cos(5x), [-pi, pi, -pi, pi], "trig")
    @test isPeriodicTech(f)
end
