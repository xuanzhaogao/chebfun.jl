# Port of tests/spherefunv/test_conj_imag_real.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefunv/conj_imag_real" begin
    # Test CONJ, IMAG, REAL
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps

    # Test function
    f = spherefun((x, y, z) -> cos((x + 0.1) * y * z))
    # Spherefunv
    u = grad(f)

    # Get some random points on the sphere for testing (MATLAB's
    # rng(7); lam0 = rand; th0 = rand).
    lam0 = reinterpret(Float64, 0x3fb388f0a7465c98)
    th0 = reinterpret(Float64, 0x3fe8f5184146a0a7)

    # u is real so conjugate is real and same as u
    v = conj(u)
    @test norm(u(lam0, th0) - v(lam0, th0)) < tol

    # u is real so real(u) is the same as u
    v = real(u)
    @test norm(u(lam0, th0) - v(lam0, th0)) < tol

    # u is real so imag(u) is zero
    v = imag(u)
    @test norm(v) < tol

    # Developer note: If complex-valued spherefun and spherefunv objects are
    # allowed then more tests should be added here.
end
