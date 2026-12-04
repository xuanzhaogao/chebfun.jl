# Port of tests/ballfun/test_mtimes.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/mtimes" begin
    pref = chebfunpref()
    tol = 1e4 * pref.techPrefs.chebfuneps

    # Test with function coeffs 1
    f = ballfun(ones(21, 20, 22))
    g = ballfun(2 * ones(21, 20, 22))
    @test norm(2 * f - g) < tol && norm(f * 2 - g) < tol
end
