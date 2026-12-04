# Port of tests/chebtech/test_quadpts.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: quadwts, chebpts, mnorm

@testset "chebtech/quadpts" begin
    for testTech in (ChebTech1, ChebTech2)
        n = 10
        w = quadwts(testTech, n)

        # Test against some low order polynomials:
        x = chebpts(testTech, n)
        @test abs(sum(w) - 2) < 2 * eps()
        @test abs(transpose(w) * x) < eps()
        @test abs(transpose(w) * x .^ 2 - 2 / 3) < 2 * eps()
        @test abs(transpose(w) * x .^ 3) < eps()
        @test abs(transpose(w) * x .^ 4 - 2 / 5) < 2 * eps()

        # Test against some basic properties:
        @test isempty(quadwts(testTech, 0))
        @test quadwts(testTech, 1) == [2]
        @test all(quadwts(testTech, 2) .== 1)
        @test mod(n, 2) != 0 || mnorm(w[1:div(n, 2)] - w[n:-1:div(n, 2)+1], Inf) < eps(Float64(n))
    end
end
