# Port of tests/spherefun/test_curl.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefun/curl" begin
    tol = 1e2 * chebfunpref().cheb2Prefs.chebfun2eps

    # Check curl returns a spherefunv:
    u = spherefun((x, y, z) -> x * y * z)
    u = curl(u)
    @test u isa SphereFunv

    # Curl of the zero function is zero:
    f = spherefun((x, y, z) -> 0 * x)
    @test norm(curl(f)) < tol

    # Check the curl of some functions:
    u = curl(spherefun((x, y, z) -> (x - y) * z))
    f = spherefun((x, y, z) -> (x - y) * y + z^2)
    g = spherefun((x, y, z) -> (y - x) * x + z^2)
    h = spherefun((x, y, z) -> -(x + y) * z)
    exact = spherefunv(f, g, h)
    @test norm(u - exact) < tol

    u = curl(spherefun((x, y, z) -> cos(4 * z)))
    f = spherefun((x, y, z) -> -4 * y * sin(4 * z))
    g = spherefun((x, y, z) -> 4 * x * sin(4 * z))
    h = spherefun((x, y, z) -> 0 * x)
    exact = spherefunv(f, g, h)
    @test norm(u - exact) < tol

    u = curl(spherefun((x, y, z) -> cos(4 * x)))
    f = spherefun((x, y, z) -> 0 * x)
    g = spherefun((x, y, z) -> -4 * z * sin(4 * x))
    h = spherefun((x, y, z) -> 4 * y * sin(4 * x))
    exact = spherefunv(f, g, h)
    @test norm(u - exact) < 100 * tol

    u = curl(spherefun((x, y, z) -> cos(4 * y)))
    f = spherefun((x, y, z) -> 4 * z * sin(4 * y))
    g = spherefun((x, y, z) -> 0 * x)
    h = spherefun((x, y, z) -> -4 * x * sin(4 * y))
    exact = spherefunv(f, g, h)
    @test norm(u - exact) < 100 * tol
end
