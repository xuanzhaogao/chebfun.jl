# Port of tests/chebfun2v/test_constructor.m
# Test the Chebfun2v constructor when performing simple arithmetic
# operations.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun2v/constructor" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps

    D = [-1 1 -1 1; -2 3 0 1]

    for kk in 1:size(D, 1)
        d = D[kk, :]
        # Check the constructor works with lots of different syntax:
        f1 = (x, y) -> cos(x * y)
        f2 = (x, y) -> sin(x) + cos(y)
        f3 = (x, y) -> exp(x) - exp(-y) + x
        g1 = chebfun2(f1, d)
        g2 = chebfun2(f2, d)
        g3 = chebfun2(f3, d)

        H1 = chebfun2v(f1, f2, d)
        H2 = chebfun2v(f1, g2, d)
        H3 = chebfun2v(g1, f2, d)
        H4 = chebfun2v(g1, g2, d)

        @test norm(H1 - H2) < tol
        @test norm(H1 - H3) < tol
        @test norm(H1 - H4) < tol

        # Now try the same thing for three components:
        H1 = chebfun2v(f1, f2, f3, d)
        H2 = chebfun2v(f1, f2, g3, d)
        H3 = chebfun2v(f1, g2, f3, d)
        H4 = chebfun2v(g1, f2, f3, d)
        H5 = chebfun2v(g1, g2, f3, d)
        H6 = chebfun2v(g1, f2, g3, d)
        H7 = chebfun2v(f1, g2, g3, d)
        H8 = chebfun2v(g1, g2, g3, d)

        @test norm(H1 - H2) < tol
        @test norm(H1 - H3) < tol
        @test norm(H1 - H4) < tol
        @test norm(H1 - H5) < tol
        @test norm(H1 - H6) < tol
        @test norm(H1 - H7) < tol
        @test norm(H1 - H8) < tol
    end
end
