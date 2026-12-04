# Port of tests/diskfunv/test_vertcat.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "diskfunv/vertcat" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb2Prefs.chebfun2eps
    f = diskfun((x, y) -> cos(2 * pi * x * y))
    g = diskfun((x, y) -> sin(2 * pi * x * y))
    F = [f; g]
    Gc = F.components
    @test norm(Gc[1] - f) < tol
    @test norm(Gc[2] - g) < tol
    G = diskfunv(f, g)
    Gc = G.components
    @test norm(Gc[1] - f) < tol
    @test norm(Gc[2] - g) < tol
    @test norm(G - F) < tol
end
