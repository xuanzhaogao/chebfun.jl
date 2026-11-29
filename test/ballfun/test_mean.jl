# Port of tests/ballfun/test_mean.m
using Chebfun, Test, LinearAlgebra
@testset "ballfun/mean" begin
    pref = chebfunpref()
    tol = pref.techPrefs.chebfuneps

    # needs spherefun: spherefun (constructor), spherefun_coeffs2spherefun, norm
    # needs diskfun: diskfun (constructor), diskfun_coeffs2diskfun, norm
    # Example 1:
    f = ballfun((x, y, z) -> 1)
    @test_broken (I = mean(f, 1); g = spherefun(1); norm(I - g) < tol)

    # Example 2:
    f = ballfun((x, y, z) -> 2)
    @test_broken (I = mean(f, 2); g = diskfun(2); norm(I - g) < tol)

    # Example 3:
    f = ballfun((x, y, z) -> 3)
    @test_broken (I = mean(f, 3); g = diskfun(3); norm(I - g) < tol)
end
