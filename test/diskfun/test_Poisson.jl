# Port of tests/diskfun/test_Poisson.m
# (MATLAB passes bc = @(t,r) ..., a function handle called with one
# argument; here the boundary data are functions of theta.)
using Chebfun, Test, LinearAlgebra
@testset "diskfun/Poisson" begin
    tol = 2e3 * chebfunpref().cheb2Prefs.chebfun2eps
    if isdefined(Chebfun, :ultraS_multmat)
        # Example 1: use laplacian to check; use nonzero bcs
        # input is a diskfun
        tru = (t, r) -> exp(-r * cos(t) - r^2 * sin(2 * t))
        tru = diskfun(tru, "polar")
        bc = t -> exp(-cos(t) - sin(2 * t))
        rhs = laplacian(tru)
        u = diskfun_poisson(rhs, bc, 100)
        @test norm(u - tru) < 2e4 * tol
        # input coeffs
        rhs = coeffs2(rhs)
        u2 = diskfun_poisson(rhs, bc, 100)
        @test norm(u2 - u) < tol
        # Example 2: use function handle
        bc = th -> 0 * th
        f = (th, r) -> -1 + 0 * th
        u = diskfun_poisson(f, bc, 100)
        exact = diskfun((t, r) -> -0.25 * r^2 + 0.25, "polar")
        @test norm(u - exact) < tol
        # Example 3: eigenfunction
        lam = 5.52007811028631
        rhs = -(lam)^2 * diskfun_harmonic(0, 2)
        tru = diskfun_harmonic(0, 2)
        u = diskfun_poisson(rhs, t -> 0 * t, 100)
        @test norm(tru - u) < tol
    else
        @test_broken false  # needs linop: ultraS_multmat, ultraS_diffmat, ultraS_convertmat
    end
end
