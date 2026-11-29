# Port of tests/diskfunv/test_diff.m
using Chebfun, Test, LinearAlgebra
using Chebfun: mpower
@testset "diskfunv/diff" begin
    tol = 1e3 * chebfunpref().cheb2Prefs.chebfun2eps
    # Check empty
    u = diskfunv()
    f = diffx(u)
    @test isempty(f) & (f isa DiskFunv)
    f = diffy(u)
    @test isempty(f) & (f isa DiskFunv)
    f = diff(u, 2, 2)
    @test isempty(f) & (f isa DiskFunv)
    if isdefined(Chebfun, :ultraS_multmat)
        # check definitions:
        f = diskfun((x, y) -> cos(3 * y^2) * sin(2 * x))
        g = diskfun((x, y) -> sin(mpower(x, 4)) * cos(5 * y))
        F = diskfunv(f, g)
        G = diskfunv(diff(f, 1, 1), diff(g, 1, 1))
        @test norm(2 * diffx(F) - diff(F, 1, 1) - G) < tol
        G = diskfunv(diff(f, 1, 3), diff(g, 1, 3))
        @test norm(2 * diffx(F, 3) - diff(F, 1, 3) - G) < tol
        G = diskfunv(diff(f, 2, 1), diff(g, 2, 1))
        @test norm(2 * diffy(F) - diff(F, 2, 1) - G) < tol
        G = diskfunv(diff(f, 2, 2), diff(g, 2, 2))
        @test norm(2 * diffy(F, 2) - diff(F, 2, 2) - G) < tol
        # Simple examples:
        F = diskfunv((x, y) -> cos(x), (x, y) -> sin(y))
        exact = diskfunv((x, y) -> -sin(x), (x, y) -> 0 * x)
        @test norm(diffx(F) - exact) < tol
        exact = diskfunv((x, y) -> 0 * x, (x, y) -> cos(y))
        @test norm(diffy(F) - exact) < tol
        f = diskfun((x, y) -> cos(3 * y^2) * sin(2 * x))
        g = diskfun((x, y) -> sin(pi * mpower(x, 4)) * cos(5 * y))
        F = diskfunv(f, g)
        exact = diskfunv((x, y) -> 2 * cos(3 * y^2) * cos(2 * x),
                         (x, y) -> 4 * pi * mpower(x, 3) * cos(pi * mpower(x, 4)) * cos(5 * y))
        @test norm(diffx(F) - exact) < tol
        exact = diskfunv((x, y) -> -6 * y * sin(3 * y^2) * sin(2 * x),
                         (x, y) -> -5 * sin(5 * y) * sin(pi * mpower(x, 4)))
        @test norm(diffy(F) - exact) < tol
    else
        @test_broken false  # needs linop: ultraS_multmat (diskfun diff)
    end
end
