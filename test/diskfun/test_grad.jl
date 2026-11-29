# Port of tests/diskfun/test_grad.m
using Chebfun, Test, LinearAlgebra
using Chebfun: mpower
@testset "diskfun/grad" begin
    tol = 1e2 * chebfunpref().cheb2Prefs.chebfun2eps
    # Check gradient of an empty diskfun is an empty diskfunv.
    u = diskfun()
    f = grad(u)
    @test isempty(f) & (f isa DiskFunv)
    if isdefined(Chebfun, :ultraS_multmat)
        # Check gradient of the zero function is zero
        f = diskfun((x, y) -> 0 * x)
        @test norm(grad(f)) < tol
        # Example 1
        u = grad(diskfun((x, y) -> mpower(x, 4) * (y - y^2)))
        f = diskfun((x, y) -> 4 * mpower(x, 3) * (y - y^2))
        g = diskfun((x, y) -> mpower(x, 4) * (1 - 2 * y))
        exact = diskfunv(f, g)
        @test norm(u - exact) < tol
        # Example 2
        u = grad(diskfun((x, y) -> cos(4 * x) * sin(x * y)))
        f = diskfun((x, y) -> -4 * sin(4 * x) * sin(x * y) + cos(4 * x) * cos(x * y) * y)
        g = diskfun((x, y) -> cos(4 * x) * cos(x * y) * x)
        exact = diskfunv(f, g)
        @test norm(u - exact) < 2 * tol
        # Example 3
        u = grad(diskfun((x, y) -> exp(-3 * (x^2 + (y + 0.2)^2))))
        f = diskfun((x, y) -> -6 * x * exp(-3 * (x^2 + (y + 0.2)^2)))
        g = diskfun((x, y) -> -6 * (y + 0.2) * exp(-3 * (x^2 + (y + 0.2)^2)))
        exact = diskfunv(f, g)
        @test norm(u - exact) < 10 * tol
        # Check that the grad and gradient give the same result.
        gradientu = gradient(diskfun((x, y) -> exp(-3 * (x^2 + (y + 0.2)^2))))
        @test isequal(u, gradientu)
    else
        @test_broken false  # needs linop: ultraS_multmat (diskfun diff)
    end
end
