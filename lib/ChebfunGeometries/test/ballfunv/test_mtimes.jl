# Port of tests/ballfunv/test_mtimes.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfunv/mtimes" begin
    pref = chebfunpref()
    tol = 1e2 * pref.techPrefs.chebfuneps

    # Test with function coeffs 1
    f = ballfun(ones(21, 22, 22))
    F = ballfunv(f, f, f)
    g = ballfun(2 * ones(21, 22, 22))
    G = ballfunv(g, g, g)
    @test norm(2 * F - G) < tol
    @test norm(F * 2 - G) < tol

    # Example 2
    # Multiply ballfunv by ballfun
    V = ballfunv((x, y, z) -> x, (x, y, z) -> y, (x, y, z) -> z)
    f = ballfun((x, y, z) -> cos(y))
    exact = ballfunv((x, y, z) -> x * cos(y), (x, y, z) -> y * cos(y), (x, y, z) -> z * cos(y))
    @test norm(V .* f - exact) < tol
    @test norm(f .* V - exact) < tol
end
