# Port of tests/ballfun/test_minus.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/minus" begin
    pref = chebfunpref()
    tol = 1e4 * pref.techPrefs.chebfuneps

    # Example 1
    f = ballfun((x, y, z) -> x + y + x^2)
    g = 2 * f
    h = g - f
    @test norm(h - f) < tol

    # Example 2
    f = ballfun((r, lam, th) -> r * cos(th), "spherical")
    g = f - 5
    exact = ballfun((r, lam, th) -> r * cos(th) - 5, "spherical")
    @test norm(g - exact) < tol
end
