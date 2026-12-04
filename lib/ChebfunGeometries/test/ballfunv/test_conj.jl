# Port of tests/ballfunv/test_conj.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfunv/conj" begin
    pref = chebfunpref()
    tol = 1e2 * pref.techPrefs.chebfuneps

    # Example 1
    f = ballfun((x, y, z) -> z)
    V = conj(ballfunv(f, f, f))
    g = ballfun((x, y, z) -> z)
    exact = ballfunv(g, g, g)
    @test norm(V - exact) < tol

    # Example 2
    f = ballfun((x, y, z) -> y + 1im * z)
    V = conj(ballfunv(f, f, f))
    g = ballfun((x, y, z) -> y - 1im * z)
    exact = ballfunv(g, g, g)
    @test norm(V - exact) < tol

    # Example 3
    f1 = ballfun((x, y, z) -> x)
    f2 = ballfun((x, y, z) -> 1im * z)
    f3 = ballfun((x, y, z) -> cos(y) + 1im * sin(x))
    V = conj(ballfunv(f1, f2, f3))
    g1 = ballfun((x, y, z) -> x)
    g2 = ballfun((x, y, z) -> -1im * z)
    g3 = ballfun((x, y, z) -> cos(y) - 1im * sin(x))
    exact = ballfunv(g1, g2, g3)
    @test norm(V - exact) < tol
end
