using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_vectoriseFlag.m
@testset "chebfun2/vectoriseFlag" begin
    pref = chebfunpref()
    tol = 10 * pref.cheb2Prefs.chebfun2eps
    # All these calls to the constructor should be the same:
    f1 = chebfun2((x, y) -> x)
    f2 = chebfun2((x, y) -> x, "vectorize")
    f3 = chebfun2((x, y) -> x, [-1, 1, -1, 1], "vectorize")
    f4 = chebfun2((x, y) -> x, "vectorize", [-1, 1, -1, 1])
    @test norm(f1 - f2) < tol
    @test norm(f1 - f3) < tol
    @test norm(f1 - f4) < tol
    # These should be the same:
    f1 = chebfun2((x, y) -> x * y)
    f2 = chebfun2((x, y) -> x * y, "vectorize")
    @test norm(f1 - f2) < tol
    # Check the following complex example:
    g = chebfun2(z -> sum(z .^ (0:9)), [-1, 1, -1, 1] * pi / 2, "vectorise")
    # Are the zeros the roots of unity?
    r = roots(g)
    @test all(abs.(abs.(r) .- 1) .< 50 * tol)
    @test abs(sum(r) + 1) < 100 * tol
end
