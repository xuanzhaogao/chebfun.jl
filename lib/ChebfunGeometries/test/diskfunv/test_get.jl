# Port of tests/diskfunv/test_get.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "diskfunv/get" begin
    pref = chebfunpref()
    tol = 1e2 * pref.cheb2Prefs.chebfun2eps
    f = diskfun((x, y) -> 1 + sin(pi * x * y) + sin(pi * x))
    g = diskfun((x, y) -> cos(1 - x * y))
    F = diskfunv(f, g)
    Fc = F.components
    G = transpose(F)
    @test norm(Fc[1] - f) < tol
    @test norm(Fc[2] - g) < tol
    @test norm(2 - F.nComponents) < tol
    @test F.isTransposed == 0
    @test G.isTransposed == 1
end
