# Port of tests/ballfun/test_tan.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/tan" begin
    pref = chebfunpref()
    tol = 1e4 * pref.techPrefs.chebfuneps

    # Example 1
    f = tan(ballfun((x, y, z) -> sin(y)))
    exact = ballfun((x, y, z) -> tan(sin(y)))
    @test norm(f - exact) < tol
end
