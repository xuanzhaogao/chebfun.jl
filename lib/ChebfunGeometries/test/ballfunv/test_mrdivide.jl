# Port of tests/ballfunv/test_mrdivide.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfunv/mrdivide" begin
    pref = chebfunpref()
    tol = 1e2 * pref.techPrefs.chebfuneps

    zero = ballfun((x, y, z) -> 0)

    # Example 1
    f = ballfun((x, y, z) -> cos(y * z))
    V = ballfunv(f, zero, zero)
    W = V / 2
    g = ballfun((x, y, z) -> cos(y * z) / 2)
    exact = ballfunv(g, zero, zero)
    @test norm(W - exact) < tol

    # Example 2
    f = ballfun((x, y, z) -> sin(y * z))
    V = ballfunv(f, f, f)
    W = V / (-3)
    g = ballfun((x, y, z) -> -sin(y * z) / 3)
    exact = ballfunv(g, g, g)
    @test norm(W - exact) < tol

    # Example 3
    f = ballfun((x, y, z) -> 2 * sin(x))
    V = ballfunv(f, zero, f)
    W = V / 1im
    g = ballfun((x, y, z) -> 2 * sin(x) / 1im)
    exact = ballfunv(g, zero, g)
    @test norm(W - exact) < tol
end
