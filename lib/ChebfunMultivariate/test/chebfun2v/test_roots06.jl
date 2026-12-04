# Port of tests/chebfun2v/test_roots06.m
# Check that the marching squares and Bezoutian agree with each other.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun2v/roots06" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb2Prefs.chebfun2eps

    ## Marching squares double counts some solutions.
    f = chebfun2((x, y) -> (y - 2 * x) * (y + 0.5 * x))
    g = chebfun2((x, y) -> x * (x^2 + y^2 - 1))
    r2 = roots([f; g], "resultant")
    @test norm(f(r2[:, 1], r2[:, 2])) < tol
    @test norm(g(r2[:, 1], r2[:, 2])) < tol

    ##
    # Marching Squares fails if 1st kind points are used. Not sure why.
    if pref.tech == ChebTech2
        f = chebfun2((x, y) -> (y - 2 * x) * (y + 0.5 * x))
        g = chebfun2((x, y) -> (x - 0.0001) * (x^2 + y^2 - 1))
        r1 = roots([f; g], "ms")
        r2 = roots([f; g], "resultant")
        exact = [1/10000 -1/20000;
                 1/10000 1/5000;
                 -2/sqrt(5) 1/sqrt(5);
                 -1/sqrt(5) -2/sqrt(5);
                 1/sqrt(5) 2/sqrt(5);
                 2/sqrt(5) -1/sqrt(5)]
        @test norm(sort(r1[:, 1]) - sort(exact[:, 1])) < 10 * tol
        @test norm(sort(r1[:, 2]) - sort(exact[:, 2])) < 10 * tol
        @test norm(sort(r2[:, 1]) - sort(exact[:, 1])) < 100 * tol
        @test norm(sort(r2[:, 2]) - sort(exact[:, 2])) < 100 * tol
    end

    ##
    f = chebfun2((x, y) -> 25 * x * y - 12)
    g = chebfun2((x, y) -> x^2 + y^2 - 1)
    r1 = roots([f; g], "ms")
    r2 = roots([f; g], "resultant")
    @test norm(sort(r1[:, 1]) - sort(r2[:, 1])) < tol
    @test norm(sort(r1[:, 2]) - sort(r2[:, 2])) < tol
end
