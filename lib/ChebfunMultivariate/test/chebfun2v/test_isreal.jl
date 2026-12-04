# Port of tests/chebfun2v/test_isreal.m
# Test chebfun2v/isreal.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun2v/isreal" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps

    f = chebfun2v((x, y) -> x, (x, y) -> y)
    @test isreal(f)

    f = chebfun2v((x, y) -> x, (x, y) -> 1im * y)
    @test !isreal(f)

    f = real(chebfun2v((x, y) -> 1im * x + y, (x, y) -> y - x))
    @test isreal(f)
end
