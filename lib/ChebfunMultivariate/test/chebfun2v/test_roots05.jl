# Port of tests/chebfun2v/test_roots05.m
# Check that the marching squares and Bezoutian agree with each other.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun2v/roots05" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb2Prefs.chebfun2eps

    ##
    rect = 2 .* [-1, 1, -1, 1]
    f = chebfun2((x, y) -> 2 * x * y * cos(y^2) * cos(2 * x) - cos(x * y), rect)
    g = chebfun2((x, y) -> 2 * sin(x * y^2) * sin(3 * x * y) - sin(x * y), rect)
    r1 = roots([f; g], "ms")
    r2 = roots([f; g], "resultant")
    @test norm(sort(r1[:, 1]) - sort(r2[:, 1])) < tol
    @test norm(sort(r1[:, 2]) - sort(r2[:, 2])) < tol
end
