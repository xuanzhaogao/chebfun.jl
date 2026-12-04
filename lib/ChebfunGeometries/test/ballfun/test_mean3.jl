# Port of tests/ballfun/test_mean3.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/mean3" begin
    pref = chebfunpref()
    tol = 1e4 * pref.techPrefs.chebfuneps

    # Test with function 1
    f = ballfun((r, lam, th) -> 1, "spherical")
    I = mean3(f)
    @test abs(I - 1) < tol
end
