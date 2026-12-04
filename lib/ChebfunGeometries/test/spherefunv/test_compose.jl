# Port of tests/spherefunv/test_compose.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefunv/compose" begin
    # Test COMPOSE().
    pref = chebfunpref()
    tol = 1e3 * pref.cheb2Prefs.chebfun2eps

    F = spherefunv((x, y, z) -> x, (x, y, z) -> y, (x, y, z) -> z)
    g = chebfun3((x, y, z) -> x + y + z)
    h_true = spherefun((x, y, z) -> x + y + z)
    h = compose(F, g)
    @test norm(h - h_true) < tol

    G = chebfun3v((x, y, z) -> x, (x, y, z) -> y, (x, y, z) -> z)
    H_true = spherefunv((x, y, z) -> x, (x, y, z) -> y, (x, y, z) -> z)
    H = compose(F, G)
    @test norm(H - H_true) < tol
end
