# Port of tests/singfun/test_chebcoeffs.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct

@testset "singfun/chebcoeffs" begin
    pref = chebfunpref()

    f = singfun(x -> sqrt(1 - x))
    c = chebcoeffs(f, 10)

    exact = [sqrt(2); -2 * sqrt(2) / 35] .* (2 / pi)
    @test length(c) == 10
    @test norm(c[[1, 4]] - exact) < 10 * eps()

    # Check second-kind coefficients.
    f = singfun(x -> (1 + x^2 + x^3) * sqrt(1 - x^2), MStruct(exponents = [0.5, 0.5]))
    c = chebcoeffs(f, 10, 2)

    exact = [8 / 5; 16 / 315] .* (2 / pi)
    @test length(c) == 10
    @test norm(c[[1, 4]] - exact) < 10 * eps()
end
