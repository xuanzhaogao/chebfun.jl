using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_roots_syntax.m
@testset "chebfun2/roots_syntax" begin
    pref = chebfunpref()
    tol = 10 * pref.cheb2Prefs.chebfun2eps
    # Try out the many different ways of calling the same algorithms.
    f = chebfun2((x, y) -> cos(7 * x^2 * y + y))
    g = chebfun2((x, y) -> cos(7 * x * y))
    r1 = roots(f, g, "resultant")
    r2 = roots(f, g, "ms")
    r3 = roots(f, g, "marchingsquares")
    r4 = roots(f, g)
    r5 = roots([f; g], "resultant")
    r6 = roots([f; g], "marchingsquares")
    r7 = roots([f; g])
    @test norm(r1 - r5) == 0
    @test norm(r2 - r3) == 0
    @test norm(r2 - r6) == 0
    @test norm(sort(r4, dims = 1) - sort(r6, dims = 1)) < tol
    @test norm(sort(r4, dims = 1) - sort(r5, dims = 1)) < tol
    @test norm(r4 - r7) == 0
end
