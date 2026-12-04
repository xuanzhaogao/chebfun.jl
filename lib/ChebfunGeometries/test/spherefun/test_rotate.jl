# Port of tests/spherefun/test_rotate.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefun/rotate" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb2Prefs.chebfun2eps
    Random.seed!(1)

    # Rotate and rotate back:
    angls = [0.1, 0.1, 0.1]
    f = randnfunsphere(0.05)
    g = rotate(f, angls[1], angls[2], angls[3])
    h = rotate(g, -angls[3], -angls[2], -angls[1])
    @test norm(f - h) < 10 * tol

    angls = [0.704147450733711, 1.158707918472494, 0.884902035498222]
    g = rotate(f, angls[1], angls[2], angls[3])
    h = rotate(g, -angls[3], -angls[2], -angls[1])
    @test norm(f - h) < 10 * tol

    # The two methods give the same result:
    f = spherefun((lam, th) -> sin(cos(th) + cos(lam - 0.2) * sin(th) + sin(lam + 0.4) * sin(th))^8)
    g = rotate(f, angls[1], angls[2], angls[3], "feval")
    h = rotate(f, angls[1], angls[2], angls[3], "nufft")
    @test norm(g - h) < 10 * tol

    # The integral is invariant:
    g = rotate(f, angls[1], angls[2], angls[3])
    @test abs(sum2(g) - sum2(f)) < tol

    # Rotation about the z-axis of a function of z only:
    f = spherefun_sphharm(21, 0)  # Only a function of z
    g = rotate(f, sqrt(2), 0, 0)
    @test norm(f - g) < tol

    # Rotation by a symmetry of the spherical harmonic:
    f = spherefun_sphharm(10, 10)
    g = rotate(f, pi / 5, 0, 0)
    @test norm(f - g) < tol

    # Octahedral symmetry:
    f = spherefun_sphharm(4, 0) + sqrt(5 / 7) * spherefun_sphharm(4, 4)
    g = rotate(f, pi / 2, pi / 2, 0)
    @test norm(f - g) < tol
    g = rotate(g, pi / 2, pi / 2, 0)
    @test norm(f - g) < tol
end
