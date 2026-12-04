# Port of tests/ballfun/test_sinh.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/sinh" begin
    pref = chebfunpref()
    tol = 1e4 * pref.techPrefs.chebfuneps

    # Example 1
    f = sinh(ballfun((x, y, z) -> y))
    exact = ballfun((x, y, z) -> sinh(y))
    @test norm(f - exact) < tol
end
