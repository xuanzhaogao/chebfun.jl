# Port of tests/ballfun/test_power.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/power" begin
    pref = chebfunpref()
    tol = 1e4 * pref.techPrefs.chebfuneps

    # Test with function r*cos(lam)*sin(th) to the power 5
    f = ballfun((r, lam, th) -> r * cos(lam) * sin(th), "spherical")
    g = power(f, 5)
    h = ballfun((r, lam, th) -> r^5 * cos(lam)^5 * sin(th)^5, "spherical")
    @test norm(g - h) < tol
    @test power(ballfun(2), ballfun(3))(0, 0, 0) ≈ 8
    @test_throws ChebfunCore.ChebfunError power(f, chebfun2(2))
end
