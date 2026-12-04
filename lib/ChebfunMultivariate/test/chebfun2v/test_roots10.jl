# Port of tests/chebfun2v/test_roots10.m
# Check that the marching squares and Bezoutian agree with each other.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace

@testset "chebfun2v/roots10" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb2Prefs.chebfun2eps

    ## (Marching Squares misses some solution along edge)
    f = chebfun2((x, y) -> (x - 1) * (cos(x * y^2) + 2))
    g = chebfun2((x, y) -> sin(8 * pi * y) * (cos(x * y) + 2))
    r2 = roots([f; g], "resultant")
    @test norm(sort(r2[:, 1]) .- 1) < tol
    @test norm(sort(r2[:, 2]) - vec(linspace(-1, 1, 17))) < tol

    # (The test problems in comments in the MATLAB test are not ported.)
end
