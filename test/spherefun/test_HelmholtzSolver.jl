# Port of tests/spherefun/test_HelmholtzSolver.m
using Chebfun, Test, LinearAlgebra, Random
@testset "spherefun/HelmholtzSolver" begin
    # needs linop: trigspec_diffmat, trigspec_multmat (the spectral matrices
    # used by spherefun_helmholtz); the checks switch on when linop is merged.
    if !isdefined(Chebfun, :trigspec_diffmat)
        for _ in 1:40
            @test_broken false
        end
    else
        tol = 1e-10
        # Test with the spherical harmonics, which are eigenfunctions of the
        # Laplacian, for even and odd discretization sizes:
        for k in [1, 2, 3, 4]
            if k == 1
                m = 60; n = 40
            elseif k == 2
                m = 61; n = 41
            elseif k == 3
                m = 62; n = 42
            else
                m = 63; n = 43
            end
            for L in 0:3
                for M in 0:L
                    f = spherefun_sphharm(L, M)
                    K = 100.1
                    u = spherefun_helmholtz((K^2 - L * (L + 1)) * f, K, m, n)
                    @test norm(u - f, 2) < 100 * tol
                end
            end
        end
    end
end
