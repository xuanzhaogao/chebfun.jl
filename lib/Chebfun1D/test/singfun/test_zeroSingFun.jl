# Port of tests/singfun/test_zeroSingFun.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using Chebfun1D: singfun_zeroSingFun

@testset "singfun/zeroSingFun" begin
    pref = chebfunpref()

    # Construct the zero SINGFUN:
    f = singfun_zeroSingFun()

    # No exponents:
    @test !any(f.exponents .!= 0)

    # Trivial smooth part:
    @test iszero(f.smoothPart)
end
