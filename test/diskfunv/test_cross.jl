# Port of tests/diskfunv/test_cross.m
using Chebfun, Test, LinearAlgebra
@testset "diskfunv/cross" begin
    tol = 1e3 * chebfunpref().cheb2Prefs.chebfun2eps
    # Test cross product of empty diskfunv.
    f = diskfunv()
    g = diskfunv()
    h = cross(f, g)
    @test isempty(h)
    # check definition
    F = diskfunv((x, y) -> cos(x), (x, y) -> sin(y))
    G = diskfunv((x, y) -> x, (x, y) -> y)
    crossF = F(1) .* G(2) - F(2) .* G(1)
    @test norm(cross(F, G) - crossF) < tol
    if isdefined(Chebfun, :ultraS_multmat)
        # Test that the cross product of the same vector valued function is zero.
        f = diskfun((x, y) -> cos((x + 0.1) * y))
        u = grad(f)
        h = cross(u, u)
        @test norm(h) < tol
    else
        @test_broken false  # needs linop: ultraS_multmat (diskfun diff)
    end
end
