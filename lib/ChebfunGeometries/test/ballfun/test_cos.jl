# Port of tests/ballfun/test_cos.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/cos" begin
    pref = chebfunpref()
    tol = 1e2 * pref.techPrefs.chebfuneps

    # Example 1
    f = cos(ballfun((x, y, z) -> x))
    exact = ballfun((x, y, z) -> cos(x))
    @test norm(f - exact) < tol
end
