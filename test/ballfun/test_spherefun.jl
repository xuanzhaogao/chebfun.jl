# Port of tests/ballfun/test_spherefun.m
using Chebfun, Test, LinearAlgebra
@testset "ballfun/spherefun" begin
    pref = chebfunpref()
    tol = 1e2 * pref.techPrefs.chebfuneps

    # needs spherefun: spherefun_coeffs2spherefun, spherefun (constructor), minus, norm
    # Example 1
    f = ballfun((x, y, z) -> cos(x * y))
    @test_broken (g = spherefun(f); h = spherefun((x, y, z) -> cos(x * y)); norm(g - h) < tol)

    # Example 2
    f = ballfun((x, y, z) -> sin(z))
    @test_broken (g = spherefun(f, 0.5); h = spherefun((x, y, z) -> sin(0.5 * z)); norm(g - h) < tol)

    # Example 3
    f = ballfun((x, y, z) -> x)
    @test_broken (g = f(10, :, :, "spherical"); h = spherefun((x, y, z) -> 10 * x); norm(g - h) < tol)
end
