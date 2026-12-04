# Port of tests/spherefun/test_biharm.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid

# Sample error of the approximation g of h on a tensor grid.
function _test_sph_biharm_SampleError(h, g)
    m = 6
    n = m
    x = trigpts(2 * n, [-pi, pi])
    y = linspace(0, pi, m)
    L2, T2 = meshgrid(x, y)
    F = feval(h, L2, T2)
    approx = fevalm(g, x, y)
    return norm(vec(F) - vec(approx), Inf)
end

@testset "spherefun/biharm" begin
    tol = 1e4 * chebfunpref().cheb2Prefs.chebfun2eps
    # Check that the spherical harmonics are eigenfunctions of the
    # bi-harmonic operator.
    for ell in [1, 2, 4, 5]
        for m in 0:ell
            f = spherefun_sphharm(ell, m)
            lap2 = biharm(f)
            # The rank should not change.
            @test length(lap2.pivotValues) == length(f.pivotValues)
            @test _test_sph_biharm_SampleError((ell * (ell + 1))^2 * f, lap2) < (ell * (ell + 1))^2 * tol
        end
    end
end
