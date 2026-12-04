# Port of tests/chebfun2v/test_laplacian.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun2v/laplacian" begin
    pref = chebfunpref()
    tol = 50 * pref.cheb2Prefs.chebfun2eps

    # Check definition:
    F = chebfun2v((x, y) -> cos(x), (x, y) -> sin(y))
    lapF1 = diff(F(1), 2, 1) + diff(F(1), 2, 2)
    lapF2 = diff(F(2), 2, 1) + diff(F(2), 2, 2)
    lapF = laplacian(F)
    @test norm(lapF1 - lapF(1)) < tol
    @test norm(lapF2 - lapF(2)) < tol

    # Check definition:
    F = chebfun2v((x, y) -> cos(x), (x, y) -> sin(y), (x, y) -> x * y + y^2)
    lapF1 = diff(F(1), 2, 1) + diff(F(1), 2, 2)
    lapF2 = diff(F(2), 2, 1) + diff(F(2), 2, 2)
    lapF3 = diff(F(3), 2, 1) + diff(F(3), 2, 2)
    lapF = laplacian(F)
    @test norm(lapF1 - lapF(1)) < tol
    @test norm(lapF2 - lapF(2)) < tol
    @test norm(lapF3 - lapF(3)) < tol
end
