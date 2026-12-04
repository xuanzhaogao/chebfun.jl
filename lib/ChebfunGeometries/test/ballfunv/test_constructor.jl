# Port of tests/ballfunv/test_constructor.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfunv/constructor" begin
    pref = chebfunpref()
    tol = 1e2 * pref.techPrefs.chebfuneps

    # Can we make a ballfun object:
    # Example 1
    n = 10
    f = ballfun(ones(n, n, n))
    g = ballfunv(f, f, f)
    @test g isa BallFunv

    # Example 2
    v = ballfunv((x, y, z) -> x * z, (x, y, z) -> y, (x, y, z) -> y * x)
    vx = ballfun((x, y, z) -> x * z)
    vy = ballfun((x, y, z) -> y)
    vz = ballfun((x, y, z) -> y * x)
    w = ballfunv(vx, vy, vz)
    @test norm(v - w) < tol

    # Example 3
    vx = ballfun((x, y, z) -> x * z)
    vy = ballfun((x, y, z) -> y)
    vz = ballfun((x, y, z) -> y * x)
    v = [vx; vy; vz]
    w = ballfunv(vx, vy, vz)
    @test norm(v - w) < tol
end
