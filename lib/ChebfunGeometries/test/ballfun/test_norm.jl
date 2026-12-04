# Port of tests/ballfun/test_norm.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/norm" begin
    pref = chebfunpref()
    tol = 1e4 * pref.techPrefs.chebfuneps

    # Example 1
    f = ballfun((r, lam, th) -> 1, "spherical")
    norm_f = norm(f)
    norm_exact = sqrt(4 * pi / 3)
    @test abs(norm_f - norm_exact) < tol
end
