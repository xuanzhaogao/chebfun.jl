# Port of tests/chebtech/test_bary.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: techPref, chebpts, bary, linspace, mnorm

@testset "chebtech/bary" begin
    pref = techPref(ChebTech2)
    tol = 20 * pref.chebfuneps
    for testclass in (ChebTech1, ChebTech2)
        k = 14
        m = 10

        x = chebpts(testclass, k)
        f = x -> sin(x)
        y = linspace(-1, 1, m)
        fx = f.(x)
        fy = f.(y)

        # Second kind formula
        @test mnorm(bary(testclass, y, fx) - fy) < tol
        @test mnorm(bary(testclass, y, [fx fx]) - [fy fy]) < tol
    end
end
