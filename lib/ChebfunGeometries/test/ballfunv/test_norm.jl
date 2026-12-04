# Port of tests/ballfunv/test_norm.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfunv/norm" begin
    pref = chebfunpref()
    tol = 1e2 * pref.techPrefs.chebfuneps

    # Example 1
    f = ballfun((r, lam, th) -> 1, "spherical")
    v = ballfunv(f, f, f)
    norm_v = norm(v)
    norm_exact = sqrt(3 * (4 * pi / 3))
    @test abs(norm_v - norm_exact) < tol
end
