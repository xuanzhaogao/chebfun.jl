# Port of tests/spherefun/test_Poisson.m
using Chebfun, Test, LinearAlgebra, Random
@testset "spherefun/Poisson" begin
    # needs linop: trigspec_diffmat, trigspec_multmat (the spectral matrices
    # used by spherefun_poisson); the checks switch on when linop is merged.
    if !isdefined(Chebfun, :trigspec_diffmat)
        for _ in 1:6
            @test_broken false
        end
    else
        m = 40
        n = 40
        tol = 1e3 * chebfunpref().cheb2Prefs.chebfun2eps

        # Example 1:
        f = spherefun((lam, th) -> -6 * cos(lam) * cos(th) * sin(th))
        exact = spherefun((lam, th) -> sin(th) * cos(th) * cos(lam))
        u = spherefun_poisson(f, 0, m, n)
        @test norm(u - exact, Inf) < tol

        # Example 2:
        f = spherefun((lam, th) -> -4 * (3 * cos(th) + 5 * cos(3 * th)) * sin(lam) * sin(th))
        exact = spherefun((lam, th) -> -2 * sin(lam) * sin(2 * th) * sin(th)^2)
        u = spherefun_poisson(f, 0, m, n)
        @test norm(u - exact, Inf) < tol

        # Example 3:
        f = spherefun((lam, th) -> -6 * (-1 + 5 * cos(2 * th)) * sin(lam) * sin(2 * th))
        exact = spherefun((lam, th) -> -2 * sin(lam) * sin(2 * th) * sin(th)^2 -
                          sin(lam) * sin(th) * cos(th) + 0.5 * sin(lam) * sin(2 * th) * cos(2 * th))
        u = spherefun_poisson(f, 0, m, n)
        @test norm(u - exact, Inf) < tol

        # Check that the mean is zero:
        @test abs(mean2(u)) < tol

        # Check that the mean of the right-hand side is removed:
        f = spherefun((x, y, z) -> 1 + x)
        warning_off("CHEBFUN:SPHEREFUN:POISSON:meanRHS")
        u = spherefun_poisson(f, 0, 10)
        warning_on("CHEBFUN:SPHEREFUN:POISSON:meanRHS")
        g = spherefun((x, y, z) -> x)
        v = spherefun_poisson(g, 0, 10)
        @test norm(u - v) < tol

        # Check that the constant is imposed:
        f = spherefun((x, y, z) -> x * y * z)
        u = spherefun_poisson(f, 1, 10)
        @test abs(mean2(u) - 1) < tol
    end
end
