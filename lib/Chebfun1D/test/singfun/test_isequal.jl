# Port of tests/singfun/test_isequal.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct
using Chebfun1D: singfun_zeroSingFun

@testset "singfun/isequal" begin
    pref = chebfunpref()

    # create an empty SINGFUN
    f = singfun()
    g = singfun()
    # following Matlab conventions, two empty objects are equal
    @test isequal(f, g)

    # create a zero SINGFUN
    f = singfun_zeroSingFun()
    g = singfun_zeroSingFun()
    @test isequal(f, g)

    # create a non-zero SINGFUN
    data = MStruct()
    data.exponents = [-1, 0]
    f = singfun(x -> 1 / (1 + x), data)
    g = singfun(x -> 1 / (1 + x), data)

    # Test
    @test isequal(f, g)

    # create two different non-zero SINGFUN
    data.exponents = [-1, 0]
    data.singType = ["pole", "none"]
    f = singfun(x -> 1 / (1 + x), data, pref)
    data.exponents = [-1.8, 0]
    data.singType = ["sing", "none"]
    g = singfun(x -> 1 / (1 + x), data, pref)

    # Test
    @test !isequal(f, g)

    # create two different non-zero SINGFUN
    data.exponents = [-1, 0]
    data.singType = ["pole", "none"]
    f = singfun(x -> cos(x) / (1 + x), data, pref)
    data.exponents = [-1, 0]
    data.singType = ["pole", "none"]
    g = singfun(x -> sin(x) / (1 + x), data, pref)

    # Test
    @test !isequal(f, g)
end
