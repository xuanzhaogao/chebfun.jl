# Port of tests/singfun/test_isempty.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct
using Chebfun1D: singfun_zeroSingFun

@testset "singfun/isempty" begin
    # create an empty SINGFUN
    f = singfun()

    # create a zero SINGFUN
    g = singfun_zeroSingFun()

    # create a non-zero SINGFUN
    data = MStruct()
    data.exponents = [-1, 0]
    h = singfun(x -> 1 / (1 + x), data)

    # Test
    @test isempty(f)
    @test !isempty(g)
    @test !isempty(h)
end
