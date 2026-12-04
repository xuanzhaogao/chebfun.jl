# Port of tests/ballfun/test_diskfun.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/diskfun" begin
    pref = chebfunpref()
    tol = 1e3 * pref.techPrefs.chebfuneps

    # needs diskfun: diskfun (constructor from values and from a function), minus, norm
    # Example 1
    f = ballfun((x, y, z) -> cos(x * y))
    @test (g = diskfun(f); h = diskfun((x, y) -> cos(x * y)); norm(g - h) < tol)

    # Example 2
    f = ballfun((x, y, z) -> cos(x * y))
    @test (g = diskfun(f, "z"); h = diskfun((x, y) -> cos(x * y)); norm(g - h) < tol)

    # Example 3
    f = ballfun((x, y, z) -> x * z)
    @test (g = diskfun(f, "y"); h = diskfun((x, y) -> x * y); norm(g - h) < tol)

    # Example 4
    f = ballfun((x, y, z) -> x * y)
    @test (g = diskfun(f, "z"); h = diskfun((x, y) -> x * y); norm(g - h) < tol)

    # Example 5
    f = ballfun((x, y, z) -> cos(z + pi * sin(pi * x)))
    @test (g = diskfun((x, y) -> cos(0.9 + pi * sin(pi * x * sqrt(1 - 0.9^2))));
                  h = f(:, :, 0.9); norm(g - h) < tol)

    # Example 6
    f = ballfun((x, y, z) -> cos(z + pi * sin(pi * x)))
    @test (g = diskfun((x, y) -> cos(-0.9 + pi * sin(pi * x * sqrt(1 - 0.9^2))));
                  h = f(:, :, -0.9); norm(g - h) < tol)
end
