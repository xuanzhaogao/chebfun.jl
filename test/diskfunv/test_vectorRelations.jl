# Port of tests/diskfunv/test_vectorRelations.m
using Chebfun, Test, LinearAlgebra
@testset "diskfunv/vectorRelations" begin
    tol = 3e7 * chebfunpref().cheb2Prefs.chebfun2eps
    if isdefined(Chebfun, :ultraS_multmat)
        f = diskfun((x, y) -> cos((y + 0.1) * x))
        # Div of gradient field is laplacian:
        @test norm(div(grad(f)) - laplacian(f), Inf) < tol
        # Div of curl is zero:
        @test norm(div(curl(f)), Inf) < tol
        # curl of a gradient field is zero:
        @test norm(curl(grad(f)), Inf) < tol
        # test divgrad (laplacian of diskfunv)
        f = diskfun((x, y) -> cos(y + x) * sin(pi * x))
        g = diskfun((x, y) -> sin(pi * x * y))
        F = diskfunv(f, g)
        @test norm(divgrad(F) - (diffx(f, 2) + diffy(g, 2))) < tol
    else
        @test_broken false  # needs linop: ultraS_multmat (diskfun diff)
    end
end
