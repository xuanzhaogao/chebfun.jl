# Port of tests/singfun/test_isnan.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct

@testset "singfun/isnan" begin
    pref = chebfunpref()

    # The order of the exponents:
    a = 0.64
    b = -0.64
    c = 1.28
    d = -1.28

    data = MStruct()

    # fractional root at the left endpoint
    data.exponents = [a, 0]
    data.singType = ["root", "none"]
    f = singfun(x -> (1 + x)^a * exp(x), data, pref)
    @test !isnan(f)

    # fractional pole at the left endpoint
    data.exponents = [d, 0]
    data.singType = ["sing", "none"]
    f = singfun(x -> (1 + x)^d * sin(x), data, pref)
    @test !isnan(f)

    # fractional pole at the left endpoint
    data.exponents = [d, 0]
    data.singType = ["sing", "none"]
    f = singfun(x -> (1 + x)^d * sin(x), data, pref)
    g = NaN * f
    @test isnan(g)
end
