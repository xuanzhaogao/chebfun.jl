# Port of tests/chebfun2v/test_roots09.m
# Check that the marching squares and Bezoutian agree with each other.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun2v/roots09" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb2Prefs.chebfun2eps

    ##
    f = chebfun2((x, y) -> x^2 + y^2 - 0.9^2)
    g = chebfun2((x, y) -> sin(x * y))
    r1 = roots([f; g], "ms")
    r2 = roots([f; g], "resultant")
    @test norm(sort(r1[:, 1]) - sort(r2[:, 1])) < tol
    @test norm(sort(r1[:, 2]) - sort(r2[:, 2])) < tol

    ##
    f = chebfun2((x, y) -> x^2 + y^2 - 0.49^2)
    g = chebfun2((x, y) -> (x - 0.1) * (x * y - 0.2))
    r1 = roots([f; g], "ms")
    r2 = roots([f; g], "resultant")
    @test norm(sort(r1[:, 1]) - sort(r2[:, 1])) < tol
    @test norm(sort(r1[:, 2]) - sort(r2[:, 2])) < tol
end
