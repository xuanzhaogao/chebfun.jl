# Port of tests/chebfun2v/test_divergence.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun2v/divergence" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps

    # Check definition:
    F = chebfun2v((x, y) -> cos(x), (x, y) -> sin(y))
    divF = diff(F(1), 1, 2) + diff(F(2), 1, 1)
    @test norm(divF - divergence(F)) < tol

    # check third component is ignored:
    F = chebfun2v((x, y) -> cos(x), (x, y) -> sin(y), (x, y) -> cos(x))
    divF = diff(F(1), 1, 2) + diff(F(2), 1, 1)
    @test norm(divF - divergence(F)) < tol

    # Check divergence of gradient is laplacian:
    f = chebfun2((x, y) -> cos(x * y))
    @test norm(laplacian(f) - divergence(gradient(f))) < tol
end
