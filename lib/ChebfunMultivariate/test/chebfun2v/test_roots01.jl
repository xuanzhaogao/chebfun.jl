# Port of tests/chebfun2v/test_roots01.m
# Check that the marching squares and Bezoutian agree with each other.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun2v/roots01" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb2Prefs.chebfun2eps

    ##
    f = chebfun2((x, y) -> 144 * (x^4 + y^4) - 225 * (x^2 + y^2) + 350 * x^2 * y^2 + 81)
    g = chebfun2((x, y) -> y - x^6)
    r1 = roots([f; g], "ms")
    r2 = roots([f; g], "resultant")
    @test norm(sort(r1[:, 1]) - sort(r2[:, 1])) < tol
    @test norm(sort(r1[:, 2]) - sort(r2[:, 2])) < tol

    ##
    f = chebfun2((x, y) -> (y^2 - x^3) * ((y - 0.7)^2 - (x - 0.3)^3) *
                           ((y + 0.2)^2 - (x + 0.8)^3) * ((y + 0.2)^2 - (x - 0.8)^3))
    g = chebfun2((x, y) -> ((y + 0.4)^3 - (x - 0.4)^2) * ((y + 0.3)^3 - (x - 0.3)^2) *
                           ((y - 0.5)^3 - (x + 0.6)^2) * ((y + 0.3)^3 - (2 * x - 0.8)^3))
    r2 = roots([f; g], "resultant")
    @test size(r2, 1) == 13      # (MATLAB: ~(length(r2) - 13))
    @test norm(f(r2[:, 1], r2[:, 2])) < 1e3 * tol
    @test norm(g(r2[:, 1], r2[:, 2])) < 1e3 * tol

    ##
    f = chebfun2((x, y) -> y^2 - x^3)
    g = chebfun2((x, y) -> (y + 0.1)^3 - (x - 0.1)^2)
    r1 = roots([f; g], "ms")
    r2 = roots([f; g], "resultant")
    @test norm(sort(r1[:, 1]) - sort(r2[:, 1])) < tol
    @test norm(sort(r1[:, 2]) - sort(r2[:, 2])) < tol

    ##
    p = chebfun2((x, y) -> x - y + 0.5)
    q = chebfun2((x, y) -> x + y)
    r = roots([p; q])
    @test norm(r - [-0.25 0.25]) < tol

    p = chebfun2((x, y) -> y + x / 2 + 1 / 10)
    q = chebfun2((x, y) -> y - 2.1 * x + 2)
    r = roots([p; q], "resultant")
    @test norm(r - [0.730769230769231 -0.465384615384615]) < tol
end
