# Port of tests/chebfun2v/test_cross.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun2v/cross" begin
    pref = chebfunpref()
    tol = 10 * pref.cheb2Prefs.chebfun2eps

    # Check definition:
    F = chebfun2v((x, y) -> cos(x), (x, y) -> sin(y))
    G = chebfun2v((x, y) -> x, (x, y) -> y)
    crossF = F(1) .* G(2) - F(2) .* G(1)
    @test norm(cross(F, G) - crossF) < tol

    # Check definition:
    F = chebfun2v((x, y) -> cos(x), (x, y) -> sin(y), (x, y) -> x * y)
    G = chebfun2v((x, y) -> x, (x, y) -> y, (x, y) -> x + y)
    crossF = [F(2) .* G(3) - F(3) .* G(2);
              F(3) .* G(1) - F(1) .* G(3);
              F(1) .* G(2) - F(2) .* G(1)]
    @test norm(cross(F, G) - crossF) < tol
end
