# Port of tests/diskfunv/test_jacobian.m
using Chebfun, Test, LinearAlgebra
@testset "diskfunv/jacobian" begin
    tol = 1e2 * chebfunpref().cheb2Prefs.chebfun2eps
    # Check jacobian of an empty diskfunv is an empty diskfun.
    u = diskfunv()
    f = jacobian(u)
    @test isempty(f) & (f isa DiskFun)
    if isdefined(Chebfun, :ultraS_multmat)
        # Check definition:
        F = diskfunv((x, y) -> cos(pi * x * y), (x, y) -> sin(pi * y) * cos(pi * x))
        Fx = diffx(F)
        Fy = diffy(F)
        @test norm(jacobian(F) - (Fx(1) .* Fy(2) - Fy(1) .* Fx(2))) < tol
        # check against true value
        tru = diskfun((x, y) -> -pi^2 * y * sin(pi * x * y) * cos(pi * y) * cos(pi * x) -
                                pi^2 * x * sin(pi * x * y) * sin(pi * y) * sin(pi * x))
        @test norm(jacobian(F) - tru) < 4 * tol
    else
        @test_broken false  # needs linop: ultraS_multmat (diskfun diff)
    end
end
