# Port of tests/ballfun/test_abs.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/abs" begin
    pref = chebfunpref()
    tol = 1e2 * pref.techPrefs.chebfuneps

    # Example 1
    f = abs(ballfun((x, y, z) -> 1im * x^2))
    exact = ballfun((x, y, z) -> x^2)
    @test norm(f - exact) < tol

    # Example 2
    f = abs(ballfun((x, y, z) -> (x + 1im * y)^2))
    exact = ballfun((x, y, z) -> x^2 + y^2)
    @test norm(f - exact) < tol

    # Example 3
    exact = ballfun((r, lam, th) -> r^2, "spherical")
    f = abs(exact)
    @test norm(f - exact) < tol

    # Example 4
    exact = ballfun((x, y, z) -> x^2)
    f = abs(exact)
    @test norm(f - exact) < tol
end
