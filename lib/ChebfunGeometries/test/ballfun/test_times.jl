# Port of tests/ballfun/test_times.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/times" begin
    pref = chebfunpref()
    tol = 1e4 * pref.techPrefs.chebfuneps

    # Test with function 1, 2*3=6
    f = ballfun(2 * ones(21, 12, 22))
    g = ballfun(3 * ones(23, 20, 24))
    h = ballfun(6 * ones(25, 20, 10))
    @test norm(f * g - h) < tol
    @test norm(g * f - h) < tol
end
