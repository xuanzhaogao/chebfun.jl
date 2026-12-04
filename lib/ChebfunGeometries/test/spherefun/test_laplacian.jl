# Port of tests/spherefun/test_laplacian.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
using ChebfunCore: linspace, mexp
using ChebfunMultivariate: _sa_meshgrid as meshgrid

function _test_sph_laplacian_SampleError(h, g)
    m = 6
    n = m
    x = trigpts(2 * n, [-pi, pi])
    y = linspace(0, pi, m)
    L2, T2 = meshgrid(x, y)
    F = h isa SphereFun ? feval(h, L2, T2) : h.(L2, T2)
    approx = fevalm(g, x, y)
    return norm(vec(F) - vec(approx), Inf)
end

@testset "spherefun/laplacian" begin
    SampleError = _test_sph_laplacian_SampleError
    tol = 1e4 * chebfunpref().cheb2Prefs.chebfun2eps

    # Check that the spherical harmonics are eigenfunctions of the Laplacian.
    for ell in [1, 2, 4, 5, 7, 8, 9]
        for m in -ell:ell
            f = spherefun_sphharm(ell, m)
            lap = laplacian(f)
            # The rank should not change.
            @test length(lap.pivotValues) == length(f.pivotValues)
            @test SampleError(-ell * (ell + 1) * f, lap) < ell * (ell + 1) * tol
        end
    end

    # Gaussian
    lam0 = pi / sqrt(2)
    th0 = (sqrt(5) - 2) / 2
    sig2 = 1
    r2 = (lam, th) -> 2 * (1 - (sin(th) * sin(th0)) * cos(lam - lam0) - cos(th) * cos(th0))
    f = (lam, th) -> mexp(-sig2 * r2(lam, th))
    exact = (lam, th) -> sig2 * mexp(-sig2 * r2(lam, th)) * (-4 + r2(lam, th) *
        (2 - sig2 * (-4 + r2(lam, th))))
    lap = laplacian(spherefun(f))
    @test SampleError(exact, lap) < 10 * tol
end
