# Port of tests/diskfun/test_curl.m
using Chebfun, Test, LinearAlgebra
using Chebfun: mpower
@testset "diskfun/curl" begin
    tol = 1e2 * chebfunpref().cheb2Prefs.chebfun2eps
    if isdefined(Chebfun, :ultraS_multmat)
        # Check curl of a diskfun is a diskfunv.
        u = diskfun((x, y) -> x * y)
        u = curl(u)
        @test u isa DiskFunv
        # Check curl of the zero function is zero
        f = diskfun((x, y) -> 0 * x)
        @test norm(curl(f)) < tol
        # Example 1
        u = curl(diskfun((x, y) -> (x^2 - mpower(y, 3))))
        # Exact curl
        f = diskfun((x, y) -> -3 * y^2)
        g = diskfun((x, y) -> -2 * x)
        exact = diskfunv(f, g)
        @test norm(u - exact) < tol
        # Example 2
        u = curl(diskfun((x, y) -> cos(4 * x)))
        f = diskfun((x, y) -> 0 * x)
        g = diskfun((x, y) -> 4 * sin(4 * x))
        exact = diskfunv(f, g)
        @test norm(u - exact) < 10 * tol
        # Example 3
        u = curl(diskfun((x, y) -> cos(4 * x^2) * sin(y)))
        f = diskfun((x, y) -> cos(4 * x^2) * cos(y))
        g = diskfun((x, y) -> 8 * x * sin(4 * x^2) * sin(y))
        exact = diskfunv(f, g)
        @test norm(u - exact) < 30 * tol
    else
        @test_broken false  # needs linop: ultraS_multmat (diskfun diff)
    end
end
