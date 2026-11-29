# Port of tests/diskfun/test_biharm.m
using Chebfun, Test, LinearAlgebra, SpecialFunctions
using Chebfun: mpower
using Chebfun: _sa_meshgrid as meshgrid
@testset "diskfun/biharm" begin
    tol = 1e7 * chebfunpref().cheb2Prefs.chebfun2eps
    getPoints = function (m, n)
        x = trigpts(2 * n, [-pi, pi])
        y = chebpts(m)
        y = y[ceil(Int, m / 2):end]
        return x, y
    end
    SampleError = function (h, g)
        m = 7
        n = m - 1
        x, y = getPoints(m, n)
        L2, T2 = meshgrid(x, y)
        F = feval(h, L2, T2, "polar")
        approx = fevalm(g, x, y)
        return norm(vec(F) - vec(approx), Inf)
    end
    if isdefined(Chebfun, :ultraS_multmat)
        # Test some cylindrical harmonics
        for ell in [1, 2, 3]
            for m in 1:abs(ell)
                # find eigenvalues
                jzero = roots(chebfun(x -> besselj(ell, x), [sqrt((3 / 4)^2 * pi^2 + ell^2), (m + ell / 2) * pi]))
                jzero = jzero[m]
                f = diskfun_harmonic(ell, m)
                lap2 = biharm(f)
                @test SampleError(mpower(jzero, 4) * f, lap2) < 2 * mpower(jzero, 4) * tol
            end
        end
    else
        @test_broken false  # needs linop: ultraS_multmat (diskfun diff)
    end
end
