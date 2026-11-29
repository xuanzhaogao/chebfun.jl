# Port of tests/diskfun/test_helmholtz.m
# (MATLAB passes bc = @(t,r) ..., a function handle called with one
# argument; here the boundary data are functions of theta.)
using Chebfun, Test, LinearAlgebra
using Chebfun: mpower
@testset "diskfun/helmholtz" begin
    tol = 2e3 * chebfunpref().cheb2Prefs.chebfun2eps
    if isdefined(Chebfun, :ultraS_multmat)
        # Example 1: should return same result as poisson when K = 0
        tru = (t, r) -> exp(-r * cos(t) - r^2 * sin(2 * t))
        tru = diskfun(tru, "polar")
        bc = t -> exp(-cos(t) - sin(2 * t))
        rhs = laplacian(tru)
        u = diskfun_poisson(rhs, bc, 100)
        v = diskfun_helmholtz(rhs, 0, bc, 100)
        @test norm(v - tru) < 2e4 * tol
        @test norm(v - u) < 2e4 * tol
        # example 2: try different values of k
        k = [0.05, 0.25, 1, pi, 7]
        for j in 1:5
            utru = diskfun((x, y) -> cos(5 * (x + y) - 0.2) + sin(3 * x * y))
            f = lap(utru) + k[j]^2 * utru
            bc = utru(:, 1)
            u = diskfun_helmholtz(f, k[j], bc, 257, 256)
            @test norm(utru - u) < 5e4 * tol
        end
        # input coeffs
        K = sqrt(2)
        utru = diskfun((t, r) -> cos(mpower(r, 5) * sin(5 * t)) - (r)^2, "polar")
        bc = utru(:, 1)
        rhs = lap(utru) + K^2 * utru
        rhs = coeffs2(rhs)
        u = diskfun_helmholtz(rhs, K, bc, 100)
        @test norm(u - utru) < tol
        # input function handle
        K = 2
        rhs = (t, r) -> 3 * cos(r * cos(t)) + cos(r * sin(t))
        utru = (1 / 3) * diskfun(rhs, "polar")
        bc = utru(:, 1)
        u = diskfun_helmholtz(rhs, K, bc, 100)
        @test norm(u - utru) < tol
        # Example 3: eigenfunction of laplacian
        lam = 5.52007811028631^2 # eigenvalue
        K = sqrt(lam + 1)
        rhs = diskfun_harmonic(0, 2)
        u = diskfun_helmholtz(rhs, K, t -> 0 * t, 100)
        @test norm(u - rhs) < tol
    else
        @test_broken false  # needs linop: ultraS_multmat, ultraS_diffmat, ultraS_convertmat
    end
end
