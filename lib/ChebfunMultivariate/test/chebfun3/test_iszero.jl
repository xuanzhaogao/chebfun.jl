# Port of tests/chebfun3/test_iszero.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/iszero" begin
    f = chebfun3(0)
    @test iszero(f)
    f = chebfun3([])
    @test iszero(f)
    f = chebfun3(2)
    @test !iszero(f)
    f = chebfun3((x, y, z) -> x + y - z)
    @test !iszero(f)
end
