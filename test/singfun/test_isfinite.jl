# Port of tests/singfun/test_isfinite.m
using Chebfun, Test, LinearAlgebra, Random
using Chebfun: MStruct

@testset "singfun/isfinite" begin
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
    @test isfinite(f)

    # fractional pole at the left endpoint
    data.exponents = [d, 0]
    data.singType = ["sing", "none"]
    f = singfun(x -> (1 + x)^d * sin(x), data, pref)
    @test !isfinite(f)
end
