# Port of tests/chebfun2v/test_roots02.m
# Check that the marching squares and Bezoutian agree with each other.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun2v/roots02" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb2Prefs.chebfun2eps

    ##
    f = chebfun2((x, y) -> cos(10 * x * y))
    g = chebfun2((x, y) -> x + y^2)
    r1 = roots([f; g], "ms")
    r2 = roots([f; g], "resultant")
    @test norm(sort(r1[:, 1]) - sort(r2[:, 1])) < tol
    @test norm(sort(r1[:, 2]) - sort(r2[:, 2])) < tol

    ##
    f = chebfun2((x, y) -> x)
    g = chebfun2((x, y) -> (x - 0.9999)^2 + y^2 - 1)
    r1 = roots([f; g], "ms")
    r2 = roots([f; g], "resultant")
    @test norm(sort(r1[:, 1]) - sort(r2[:, 1])) < tol
    @test norm(sort(r1[:, 2]) - sort(r2[:, 2])) < tol

    ## Boyd's problem in Chebfun workshop talk.
    f = chebfun2((x, y) -> sin(4 * (x + y / 10 + pi / 10)))
    g = chebfun2((x, y) -> cos(2 * (x - 2 * y + pi / 7)))
    r1 = roots([f; g], "ms")
    r2 = roots([f; g], "resultant")
    @test norm(sort(r1[:, 1]) - sort(r2[:, 1])) < tol
    @test norm(sort(r1[:, 2]) - sort(r2[:, 2])) < tol

    # (The two slow problems that are commented out in the MATLAB test are
    # not ported.)
end
