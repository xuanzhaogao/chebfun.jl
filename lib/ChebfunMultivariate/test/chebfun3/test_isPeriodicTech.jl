# Port of tests/chebfun3/test_isPeriodicTech.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/isPeriodicTech" begin
    f = chebfun3((x, y, z) -> x)
    @test !isPeriodicTech(f)
    f = chebfun3((x, y, z) -> cos(pi * x), "trig")
    @test isPeriodicTech(f)
    f = chebfun3((x, y, z) -> exp(1im * pi * x), "trig")
    @test isPeriodicTech(f)
    f = chebfun3((x, y, z) -> cos(x) * sin(z), [-pi, pi, -pi, pi, -pi, pi], "trig")
    @test isPeriodicTech(f)
end
