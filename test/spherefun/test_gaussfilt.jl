# Port of tests/spherefun/test_gaussfilt.m
using Chebfun, Test, LinearAlgebra, Random
@testset "spherefun/gaussfilt" begin
    # needs linop: trigspec_diffmat, trigspec_multmat (gaussfilt calls
    # spherefun_helmholtz); the checks switch on when linop is merged.
    if !isdefined(Chebfun, :trigspec_diffmat)
        for _ in 1:6
            @test_broken false
        end
    else
        tol = 1e3 * chebfunpref().cheb2Prefs.chebfun2eps

        # Filtering a constant gives the constant:
        f = spherefun((lam, th) -> 1 + 0 * lam)
        g = gaussfilt(f)
        @test norm(f - g) < tol

        f = spherefun((lam, th) -> 1 + 0 * lam)
        g = gaussfilt(f, 2)
        @test norm(f - g) < tol

        # Filtering decreases the norm:
        f = spherefun_sphharm(13, 7)
        sig = [1, 10, 100]
        for j in eachindex(sig)
            # (MATLAB uses gaussfilt(f, 100) for each j.)
            g = gaussfilt(f, 100)
            @test norm(g) < norm(f)
            f = g
        end

        # The mean is preserved:
        f = 2 + spherefun_sphharm(12, 5) # Mean of this function is 2.
        g = gaussfilt(f, 2)
        @test abs(mean2(g) - 2) < tol
    end
end
