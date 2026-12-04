# Port of tests/chebfun2v/test_roots03.m
# Check that the marching squares and Bezoutian agree with each other.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun2v/roots03" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb2Prefs.chebfun2eps

    ## (Marching squares fails)
    f = chebfun2((x, y) -> ((x - 0.3)^2 + 2 * (y + 0.3)^2 - 1))
    g = chebfun2((x, y) -> ((x - 0.49)^2 + (y + 0.5)^2 - 1) * ((x + 0.5)^2 + (y + 0.5)^2 - 1) *
                           ((x - 1)^2 + (y - 0.5)^2 - 1))
    r2 = roots([f; g], "resultant")
    @test size(r2, 1) == 4
    @test norm(f(r2[:, 1], r2[:, 2])) < tol
    @test norm(g(r2[:, 1], r2[:, 2])) < 1e2 * tol

    ## (Marching Squares misses a root)
    f = chebfun2((x, y) -> ((x - 0.1)^2 + 2 * (y - 0.1)^2 - 1) * ((x + 0.3)^2 + 2 * (y - 0.2)^2 - 1) *
                           ((x - 0.3)^2 + 2 * (y + 0.15)^2 - 1) * ((x - 0.13)^2 + 2 * (y + 0.15)^2 - 1))
    g = chebfun2((x, y) -> (2 * (x + 0.1)^2 + (y + 0.1)^2 - 1) * (2 * (x + 0.1)^2 + (y - 0.1)^2 - 1) *
                           (2 * (x - 0.3)^2 + (y - 0.15)^2 - 1) * ((x - 0.21)^2 + 2 * (y - 0.15)^2 - 1))
    r2 = roots([f; g], "resultant")
    @test size(r2, 1) == 45
    @test norm(f(r2[:, 1], r2[:, 2])) < 10 * tol
    @test norm(g(r2[:, 1], r2[:, 2])) < 100 * tol
end
