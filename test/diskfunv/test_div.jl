# Port of tests/diskfunv/test_div.m
using Chebfun, Test, LinearAlgebra
@testset "diskfunv/div" begin
    tol = 1e2 * chebfunpref().cheb2Prefs.chebfun2eps
    # Check divergence of an empty diskfunv is an empty diskfun.
    u = diskfunv()
    f = div(u)
    @test isempty(f) & (f isa DiskFun)
    if isdefined(Chebfun, :ultraS_multmat)
        # Check definition:
        F = diskfunv((x, y) -> cos(x), (x, y) -> sin(y))
        divF = diff(F(1), 1, 1) + diff(F(2), 2, 1)
        @test norm(divF - divergence(F)) < tol
        # Check divergence of the zero field is zero
        f = diskfun((x, y) -> 0 * x)
        u = diskfunv(f, f)
        @test norm(div(u)) < tol
        # Check divergence of gradient is laplacian:
        f = diskfun((x, y) -> cos(x * y))
        @test norm(laplacian(f) - divergence(gradient(f))) < tol
        # Check that the div and divergence give the same result.
        divergenceu = divergence(u)
        divu = div(u)
        @test isequal(divu, divergenceu)
    else
        @test_broken false  # needs linop: ultraS_multmat (diskfun diff)
    end
end
