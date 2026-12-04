# Port of tests/chebfun2v/test_roots07.m
# Check that the marching squares and Bezoutian agree with each other.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun2v/roots07" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb2Prefs.chebfun2eps

    ##
    f = chebfun2((x, y) -> (x^2 + y^2 - 1) * (x - 1.1))
    g = chebfun2((x, y) -> (25 * x * y - 12) * (x - 1.1))
    r1 = roots([f; g], "ms")
    r2 = roots([f; g], "resultant")
    @test norm(sort(r1[:, 1]) - sort(r2[:, 1])) < tol
    @test norm(sort(r1[:, 2]) - sort(r2[:, 2])) < tol

    ## (Marching squares misses some solutions)
    f = chebfun2((x, y) -> y^4 + (-1) * y^3 + (2 * x^2) * (y^2) + (3 * x^2) * y + (x^4))
    gh = (x, y) -> y^10 - 2 * (x^8) * (y^2) + 4 * (x^4) * y - 2
    g = chebfun2((x, y) -> gh(2 * x, 2 * (y + 0.5)))
    r2 = roots([f; g], "resultant")
    @test norm(f(r2[:, 1], r2[:, 2])) < tol
    @test norm(g(r2[:, 1], r2[:, 2])) < 1000 * tol

    ## (Marching squares misses a solution)
    a = 1e-9
    rect = a .* [-1, 1, -1, 1]
    f = chebfun2((x, y) -> cos(x * y / a^2) + sin(3 * x * y / a^2), rect)
    g = chebfun2((x, y) -> cos(y / a) - cos(2 * x * y / a^2), rect)
    r2 = roots([f; g], "resultant")
    @test norm(f(r2[:, 1], r2[:, 2])) < 1000 * tol
    @test norm(g(r2[:, 1], r2[:, 2])) < 1000 * tol
end
