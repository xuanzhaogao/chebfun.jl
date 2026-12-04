# Port of tests/spherefunv/test_transpose.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefunv/transpose" begin
    # Test transpose and ctranspose
    tol = 10 * chebfunpref().cheb2Prefs.chebfun2eps

    # Test empty spherefunv.
    f = spherefunv()
    @test isempty(f')
    @test isempty(transpose(f))

    # Test function
    f = spherefun((x, y, z) -> cos((x + 0.1) * y * z))
    # Spherefunv
    u = grad(f)

    m, n, p = size(u')
    @test all([isinf(m), isinf(n), p == 3])
    m, n, p = size(transpose(u))
    @test all([isinf(m), isinf(n), p == 3])

    # Check transpose and ctranspose give the same results for real-valued
    # spherefunv objects.
    w = u' - transpose(u)
    # (MATLAB's rng(10); lam0 = rand; th0 = rand.)
    lam0 = reinterpret(Float64, 0x3fe8aea8a131ee71)
    th0 = reinterpret(Float64, 0x3f953fffbf4eb900)
    @test norm(w(lam0, th0)) < tol

    # Check transpose of transpose is the original u.
    v = transpose(u)
    @test norm(u - transpose(v)) < tol

    # Check u'*u is a spherefun.
    @test (u' * u) isa SphereFun
end
