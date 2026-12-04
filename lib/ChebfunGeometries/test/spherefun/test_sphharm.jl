# Port of tests/spherefun/test_sphharm.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefun/sphharm" begin
    tol = 1e2 * chebfunpref().cheb2Prefs.chebfun2eps

    # Compare with explicit formulas:
    f = spherefun_sphharm(2, 1)
    g = spherefun((x, y, z) -> -sqrt(15 / 4 / pi) * x * z)
    @test norm(f - g, Inf) < tol

    f = spherefun_sphharm(2, -1)
    g = spherefun((x, y, z) -> -sqrt(15 / 4 / pi) * y * z)
    @test norm(f - g, Inf) < tol

    f = spherefun_sphharm(3, 1)
    g = spherefun((x, y, z) -> 1 / 4 * sqrt(21 / 2 / pi) * x * (1 - 5 * z^2))
    @test norm(f - g, Inf) < tol

    # Normalization:
    @test abs(sum2(spherefun_sphharm(11, 9) .^ 2) - 1) < tol
    @test abs(sum2(spherefun_sphharm(20, -8) .^ 2) - 1) < tol

    # Eigenfunctions of the Laplacian:
    tol = 1e4 * chebfunpref().cheb2Prefs.chebfun2eps
    for m in 1:10
        for ll in m:m+3
            u = spherefun_sphharm(ll, m)
            v = laplacian(u)
            @test norm(v + ll * (ll + 1) * u, Inf) < tol
        end
    end
end
