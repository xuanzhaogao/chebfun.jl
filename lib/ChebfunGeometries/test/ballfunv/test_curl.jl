# Port of tests/ballfunv/test_curl.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfunv/curl" begin
    pref = chebfunpref()
    tol = 1e2 * pref.techPrefs.chebfuneps

    # Example 1 : (0,x,xy)
    Vx = ballfun((x, y, z) -> 0)
    Vy = ballfun((r, lam, th) -> r * sin(th) * cos(lam), "spherical")
    Vz = ballfun((r, lam, th) -> r * sin(th) * cos(lam) * r * sin(th) * sin(lam), "spherical")
    V = ballfunv(Vx, Vy, Vz)
    W = curl(V)
    Exactx = ballfun((r, lam, th) -> r * sin(th) * cos(lam), "spherical")
    Exacty = ballfun((r, lam, th) -> -r * sin(th) * sin(lam), "spherical")
    Exactz = ballfun((r, lam, th) -> 1, "spherical")
    Exact = ballfunv(Exactx, Exacty, Exactz)
    @test norm(W - Exact) < tol
end
