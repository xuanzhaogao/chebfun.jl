# Port of tests/ballfun/test_mean.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/mean" begin
    pref = chebfunpref()
    tol = pref.techPrefs.chebfuneps

    # Example 1:
    f = ballfun((x, y, z) -> 1)
    @test (I = mean(f, 1); g = spherefun(1); norm(I - g) < tol)

    # Example 2:
    f = ballfun((x, y, z) -> 2)
    @test (I = mean(f, 2); g = diskfun(2); norm(I - g) < tol)

    # Example 3:
    f = ballfun((x, y, z) -> 3)
    @test (I = mean(f, 3); g = diskfun(3); norm(I - g) < tol)
end
