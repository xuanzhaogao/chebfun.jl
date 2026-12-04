# Port of tests/chebfun3v/test_divergence.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3v/divergence" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb3Prefs.chebfun3eps

    # Check definition:
    F = chebfun3v((x, y, z) -> cos(x), (x, y, z) -> sin(y), (x, y, z) -> exp(z))
    divF = diff(F(1), 1, 1) + diff(F(2), 1, 2) + diff(F(3), 1, 3)
    @test norm(divF - divergence(F)) < tol

    # Check divergence of gradient is laplacian:
    f = chebfun3((x, y, z) -> cos(x * y * z))
    @test norm(laplacian(f) - divergence(gradient(f))) < tol

    # Check definition for a Chebfun3v with two components:
    F = chebfun3v((x, y, z) -> cos(x), (x, y, z) -> sin(y) * exp(z))
    divF = chebfun3((x, y, z) -> -sin(x) + cos(y) * exp(z))
    @test norm(divF - divergence(F), Inf) < tol
end
