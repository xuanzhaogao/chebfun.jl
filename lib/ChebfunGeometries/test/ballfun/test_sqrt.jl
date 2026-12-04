# Port of tests/ballfun/test_sqrt.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/sqrt" begin
    pref = chebfunpref()
    tol = 1e8 * pref.techPrefs.chebfuneps

    # Example 1
    f = sqrt(ballfun((x, y, z) -> 2))
    exact = ballfun((x, y, z) -> sqrt(2))
    @test norm(f - exact) < tol

    # Example 2
    f = sqrt(ballfun((r, lam, th) -> r^4, "spherical"))
    exact = ballfun((r, lam, th) -> r^2, "spherical")
    @test norm(f - exact) < tol
end
