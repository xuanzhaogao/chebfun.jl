# Port of tests/chebfun3/test_domainChck.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/domainChck" begin
    ff = (x, y, z) -> cos(x + y + z)
    gg = (x, y, z) -> sin(x * y * z)
    f = chebfun3(ff)
    g = chebfun3(gg)
    @test domainCheck(f, g)

    dom = [-1, 2, -2, 1, -3, 0]
    f = chebfun3(ff, dom)
    g = chebfun3(gg, dom)
    @test domainCheck(f, g)
end
