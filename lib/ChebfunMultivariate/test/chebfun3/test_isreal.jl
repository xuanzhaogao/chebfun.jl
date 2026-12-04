# Port of tests/chebfun3/test_isreal.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/isreal" begin
    f = chebfun3((x, y, z) -> x + y - z)
    @test isreal(f)
    f = chebfun3((x, y, z) -> 1im * x + y - z)
    @test !isreal(f)
    f = real(chebfun3((x, y, z) -> 1im * x + y - z))
    @test isreal(f)
end
