# Port of tests/chebfun3/test_chebpolyval3.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun3/chebpolyval3" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb3Prefs.chebfun3eps

    # check chebpolyval3 command:
    seedRNG(0)
    exactVals = rand(4, 4, 4)
    constructorVals = chebpolyval3(chebfun3(exactVals))
    @test norm(vec(exactVals) - vec(constructorVals)) < 10 * tol

    # Check degrees are as expected:
    A = rand(3, 4, 5)
    f = chebfun3(A)
    B = chebpolyval3(f)
    @test norm(vec(A) - vec(B)) < tol
end
