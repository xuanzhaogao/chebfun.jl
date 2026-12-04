# Port of tests/chebfun2v/test_roots_slow.m
# Check that the marching squares and Bezoutian agree with each other.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun2v/roots_slow" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb2Prefs.chebfun2eps

    ## (slow one)
    f = chebfun2((x, y) -> exp(x - 2 * x^2 - y^2) * sin(10 * (x + y + x * y^2)))
    g = chebfun2((x, y) -> exp(-x + 2 * y^2 + x * y^2) * sin(10 * (x - y - 2 * x * y^2)))
    r1 = roots([f; g], "ms")
    r2 = roots([f; g], "resultant")
    @test norm(sort(r1[:, 1]) - sort(r2[:, 1])) < tol
    @test norm(sort(r1[:, 2]) - sort(r2[:, 2])) < tol
end
