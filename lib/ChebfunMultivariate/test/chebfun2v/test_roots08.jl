# Port of tests/chebfun2v/test_roots08.m
# Check that the marching squares and Bezoutian agree with each other.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun2v/roots08" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb2Prefs.chebfun2eps

    ##
    f = chebfun2((x, y) -> sin(10 * x - y / 10))
    g = chebfun2((x, y) -> cos(3 * x * y))
    r1 = roots([f; g], "ms")
    r2 = roots([f; g], "resultant")
    @test norm(sort(r1[:, 1]) - sort(r2[:, 1])) < tol
    @test norm(sort(r1[:, 2]) - sort(r2[:, 2])) < tol

    ##
    f = chebfun2((x, y) -> sin(10 * x - y / 10) + y)
    g = chebfun2((x, y) -> cos(10 * y - x / 10) - x)
    r1 = roots([f; g], "ms")
    r2 = roots([f; g], "resultant")
    @test norm(sort(r1[:, 1]) - sort(r2[:, 1])) < tol
    @test norm(sort(r1[:, 2]) - sort(r2[:, 2])) < tol
end
