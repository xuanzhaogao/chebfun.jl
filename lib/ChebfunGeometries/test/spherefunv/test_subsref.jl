# Port of tests/spherefunv/test_subsref.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefunv/subsref" begin
    # Test Spherefunv subsref() command.
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps

    # Test recursive subsref:
    f = spherefun((x, y, z) -> sin(10 * x * y * z))
    F = [f; f; f]
    G = F(1)
    exact = G.pivotValues
    @test norm(exact - F(1).pivotValues) < tol

    F = spherefunv((x, y, z) -> x, (x, y, z) -> y, (x, y, z) -> z)
    g = chebfun3((x, y, z) -> x + y + z)
    h_true = spherefun((x, y, z) -> x + y + z)
    h = g(F)
    @test norm(h - h_true) < tol

    G = chebfun3v((x, y, z) -> x, (x, y, z) -> y, (x, y, z) -> z)
    H_true = spherefunv((x, y, z) -> x, (x, y, z) -> y, (x, y, z) -> z)
    H = G(F)
    @test norm(H - H_true) < tol
end
