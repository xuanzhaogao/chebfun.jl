# Port of tests/spherefun/test_grad.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefun/grad" begin
    tol = 1e2 * chebfunpref().cheb2Prefs.chebfun2eps

    # Empty check:
    u = spherefun()
    f = grad(u)
    @test isempty(f) & (f isa SphereFunv)

    # Gradient of the zero function is zero:
    f = spherefun((x, y, z) -> 0 * x)
    @test norm(grad(f)) < tol

    # Check the gradient of some functions:
    u = grad(spherefun((x, y, z) -> (x - y) * z))
    f = spherefun((x, y, z) -> (1 + 2 * x * (y - x)) * z)
    g = spherefun((x, y, z) -> (-1 + 2 * y * (y - x)) * z)
    h = spherefun((x, y, z) -> -(x - y) * (2 * z^2 - 1))
    exact = spherefunv(f, g, h)
    @test norm(u - exact) < tol

    u = grad(spherefun((x, y, z) -> cos(4 * z)))
    f = spherefun((x, y, z) -> 4 * x * z * sin(4 * z))
    g = spherefun((x, y, z) -> 4 * y * z * sin(4 * z))
    h = spherefun((x, y, z) -> -4 * (1 - z^2) * sin(4 * z))
    exact = spherefunv(f, g, h)
    @test norm(u - exact) < tol

    u = grad(spherefun((x, y, z) -> cos(4 * x)))
    f = spherefun((x, y, z) -> 4 * (x^2 - 1) * sin(4 * x))
    g = spherefun((x, y, z) -> 4 * x * y * sin(4 * x))
    h = spherefun((x, y, z) -> 4 * x * z * sin(4 * x))
    exact = spherefunv(f, g, h)
    @test norm(u - exact) < 20 * tol

    u = grad(spherefun((x, y, z) -> cos(4 * y)))
    f = spherefun((x, y, z) -> 4 * x * y * sin(4 * y))
    g = spherefun((x, y, z) -> 4 * (y^2 - 1) * sin(4 * y))
    h = spherefun((x, y, z) -> 4 * y * z * sin(4 * y))
    exact = spherefunv(f, g, h)
    @test norm(u - exact) < 10 * tol

    # gradient is the same as grad:
    gradientu = gradient(spherefun((x, y, z) -> cos(4 * y)))
    @test isequal(u, gradientu)
end
