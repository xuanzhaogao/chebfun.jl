# Port of tests/chebfun3v/test_dot.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3v/dot" begin
    pref = chebfunpref()
    tol = 50 * pref.cheb3Prefs.chebfun3eps

    # Check definition:
    F = chebfun3v((x, y, z) -> cos(x), (x, y, z) -> sin(y), (x, y, z) -> exp(z))
    G = chebfun3v((x, y, z) -> x, (x, y, z) -> y, (x, y, z) -> z)
    dotF1 = dot(F, G)
    dotF2 = F' * G
    @test norm(dotF1 - dotF2) < tol

    # Check definition again:
    F = chebfun3v((x, y, z) -> cos(x), (x, y, z) -> sin(y), (x, y, z) -> x * y)
    G = chebfun3v((x, y, z) -> x, (x, y, z) -> y, (x, y, z) -> z)
    dotF1 = dot(F, G)
    dotF2 = F' * G
    @test norm(dotF1 - dotF2) < tol
end
