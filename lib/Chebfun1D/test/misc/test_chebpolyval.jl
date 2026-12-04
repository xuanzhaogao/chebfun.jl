# Port of tests/misc/test_chebpolyval.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random

@testset "misc/chebpolyval" begin
    # NOTE: Since CHEBPOLYVAL() is basically a wrapper to CHEBTECH/FEVAL(), this
    # is just a simple test.
    pref = chebfunpref()

    # Init:
    seedRNG(42)
    tol = 10 * pref.chebfuneps

    # Use CHEBPOLYVAL():
    n = 10
    c = rand(10, 2)
    x = rand(3, 3)
    fx1 = chebpolyval(c, x)

    # Use CHEBPOLY():
    T = chebpoly(0:9)
    Tc = T * reverse(c; dims = 1)
    fx2 = feval(Tc, x)

    # Error:
    err = ChebfunCore.mnorm(fx1 - fx2, Inf)
    @test err < n * tol

    x = chebfun(x -> x)
    f = chebpolyval(c, x)
    @test norm(f - Tc, Inf) < n * tol
end
