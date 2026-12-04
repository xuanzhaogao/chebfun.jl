# Port of tests/spherefunv/test_vertcat.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefunv/vertcat" begin
    # Test for checking that spherefunv objects work correctly
    pref = chebfunpref()
    tol = 1e3 * pref.cheb2Prefs.chebfun2eps

    f = spherefun((x, y, z) -> cos(2 * pi * x * y * z))
    g = spherefun((x, y, z) -> sin(2 * pi * x * y * z))
    h = spherefun((x, y, z) -> 1 + x * y * z)
    F = [f; g; h]
    Gc = F.components
    @test norm(Gc[1] - f) < tol
    @test norm(Gc[2] - g) < tol
    @test norm(Gc[3] - h) < tol

    G = spherefunv(f, g, h)
    Gc = G.components
    @test norm(Gc[1] - f) < tol
    @test norm(Gc[2] - g) < tol
    @test norm(Gc[3] - h) < tol

    @test norm(G - F) < tol
end
