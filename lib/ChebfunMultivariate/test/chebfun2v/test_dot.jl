# Port of tests/chebfun2v/test_dot.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun2v/dot" begin
    pref = chebfunpref()
    tol = 50 * pref.cheb2Prefs.chebfun2eps

    # Check definition:
    F = chebfun2v((x, y) -> cos(x), (x, y) -> sin(y))
    G = chebfun2v((x, y) -> x, (x, y) -> y)
    dotF1 = dot(F, G)
    dotF2 = F' * G
    @test norm(dotF1 - dotF2) < tol

    # Check definition:
    F = chebfun2v((x, y) -> cos(x), (x, y) -> sin(y), (x, y) -> x * y)
    G = chebfun2v((x, y) -> x, (x, y) -> y, (x, y) -> x + y)
    dotF1 = dot(F, G)
    dotF2 = F' * G
    @test norm(dotF1 - dotF2) < tol
end
