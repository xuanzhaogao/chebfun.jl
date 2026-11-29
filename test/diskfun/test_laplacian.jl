# Port of tests/diskfun/test_laplacian.m
using Chebfun, Test, LinearAlgebra, SpecialFunctions
using Chebfun: mpower
using Chebfun: _sa_meshgrid as meshgrid
@testset "diskfun/laplacian" begin
    tol = 4 * 1e4 * chebfunpref().cheb2Prefs.chebfun2eps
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
        for ell in [1, 2, 3, 4]
            for m in 1:abs(ell)
                # find eigenvalues
                jzero = roots(chebfun(x -> besselj(ell, x), [sqrt((3 / 4)^2 * pi^2 + ell^2), (m + ell / 2) * pi]))
                jzero = jzero[m]
                f = diskfun_harmonic(ell, m)
                lapf = laplacian(f)
                @test SampleError(-(jzero)^2 * f, lapf) < (jzero)^2 * tol
            end
        end
        # exponential
        g = (x, y) -> exp(-3 * x) * mpower(y, 4)
        f = diskfun(g)
        lapf = laplacian(f)
        exact = (x, y) -> (-3)^2 * exp(-3 * x) * mpower(y, 4) + 12 * y^2 * exp(-3 * x)
        @test SampleError(diskfun(exact), lapf) < 4e1 * tol
        # check that lap gives the same result
        lapf = lap(f)
        @test SampleError(diskfun(exact), lapf) < 4e1 * tol
    else
        @test_broken false  # needs linop: ultraS_multmat (diskfun diff)
    end
end
