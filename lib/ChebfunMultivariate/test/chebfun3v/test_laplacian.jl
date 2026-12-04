# Port of tests/chebfun3v/test_laplacian.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3v/laplacian" begin
    pref = chebfunpref()
    tol = 1e2 * pref.cheb3Prefs.chebfun3eps

    # Check definition:
    F = chebfun3v((x, y, z) -> cos(x), (x, y, z) -> sin(y), (x, y, z) -> exp(z))
    lapF = laplacian(F)
    lapF1 = diff(F(1), 2, 1) + diff(F(1), 2, 2) + diff(F(1), 2, 3)
    lapF2 = diff(F(2), 2, 1) + diff(F(2), 2, 2) + diff(F(2), 2, 3)
    lapF3 = diff(F(3), 2, 1) + diff(F(3), 2, 2) + diff(F(3), 2, 3)
    @test norm(lapF1 - lapF(1)) < tol
    @test norm(lapF2 - lapF(2)) < tol
    @test norm(lapF3 - lapF(3)) < tol

    # Check definition:
    F = chebfun3v((x, y, z) -> cos(x), (x, y, z) -> sin(y), (x, y, z) -> x * y + y^2)
    lapF = laplacian(F)
    lapF1 = diff(F(1), 2, 1) + diff(F(1), 2, 2) + diff(F(1), 2, 3)
    lapF2 = diff(F(2), 2, 1) + diff(F(2), 2, 2) + diff(F(2), 2, 3)
    lapF3 = diff(F(3), 2, 1) + diff(F(3), 2, 2) + diff(F(3), 2, 3)
    @test norm(lapF1 - lapF(1)) < tol
    @test norm(lapF2 - lapF(2)) < tol
    @test norm(lapF3 - lapF(3)) < tol
end
