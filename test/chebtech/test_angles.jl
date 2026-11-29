# Port of tests/chebtech/test_angles.m
using Chebfun, Test, LinearAlgebra
using Chebfun: chebpts, angles, mnorm

@testset "chebtech/angles" begin
    n = 10
    tol = 1e-15

    # chebtech1:
    x = chebpts(ChebTech1, n)
    t = angles(ChebTech1, n)
    @test mnorm(cos.(t) - x, Inf) < tol

    # chebtech2:
    x = chebpts(ChebTech2, n)
    t = angles(ChebTech2, n)
    @test mnorm(cos.(t) - x, Inf) < tol
end
