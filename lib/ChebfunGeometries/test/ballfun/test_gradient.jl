# Port of tests/ballfun/test_gradient.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/gradient" begin
    pref = chebfunpref()
    tol = 1e4 * pref.techPrefs.chebfuneps

    # Example 1: xyz
    f = ballfun((r, lam, th) -> r * cos(lam) * sin(th) * r * sin(lam) * sin(th) * r * cos(th), "spherical")
    v = gradient(f)
    exactx = ballfun((r, lam, th) -> r * sin(lam) * sin(th) * r * cos(th), "spherical")
    exacty = ballfun((r, lam, th) -> r * cos(lam) * sin(th) * r * cos(th), "spherical")
    exactz = ballfun((r, lam, th) -> r * cos(lam) * sin(th) * r * sin(lam) * sin(th), "spherical")
    exact = ballfunv(exactx, exacty, exactz)
    @test norm(v - exact) < tol
end
