# Port of tests/chebfun2v/test_syntax.m
# Check the Chebfun2v constructor for different syntax.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun2v/syntax" begin
    pref = chebfunpref()
    tol = 1e5 * pref.cheb2Prefs.chebfun2eps

    D = [-1 1 -1 1; -1 1 1 2]

    for jj in 1:size(D, 1)
        f = (x, y) -> cos(x) + sin(x * y)   # simple function.
        g = (x, y) -> cos(x * y)

        fcheb = chebfun2(f, D[jj, :])
        gcheb = chebfun2(g, D[jj, :])

        F1 = chebfun2v(f, g, D[jj, :])
        F2 = chebfun2v(Any[f; g], D[jj, :])     # (MATLAB cell array {f; g})
        F3 = chebfun2v(fcheb, gcheb)
        F4 = chebfun2v(fcheb, gcheb, D[jj, :])

        @test norm(F1 - F2) < tol
        @test norm(F2 - F3) < tol
        @test norm(F3 - F4) < tol
    end
end
