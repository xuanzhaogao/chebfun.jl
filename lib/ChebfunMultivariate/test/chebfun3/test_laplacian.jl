# Port of tests/chebfun3/test_laplacian.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/laplacian" begin
    pref = chebfunpref()
    tol = 50 * pref.cheb3Prefs.chebfun3eps

    F = chebfun3((x, y, z) -> cos(x * z) + sin(y * z))
    lapF = laplacian(F)
    lapF1 = diff(F, 2, 1) + diff(F, 2, 2) + diff(F, 2, 3)
    @test norm(lapF1 - lapF) < tol

    F = chebfun3((x, y, z) -> cos(x) + y * z + z^2)
    lapF = laplacian(F)
    lapF1 = diff(F, 2, 1) + diff(F, 2, 2) + diff(F, 2, 3)
    @test norm(lapF1 - lapF) < tol
end
