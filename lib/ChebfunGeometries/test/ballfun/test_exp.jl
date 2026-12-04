# Port of tests/ballfun/test_exp.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/exp" begin
    pref = chebfunpref()
    tol = 1e2 * pref.techPrefs.chebfuneps

    # Example 1
    f = exp(ballfun((x, y, z) -> z))
    exact = ballfun((x, y, z) -> exp(z))
    @test norm(f - exact) < tol
end
