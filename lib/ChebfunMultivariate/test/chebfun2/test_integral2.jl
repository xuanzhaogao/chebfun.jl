using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_integral2.m
@testset "chebfun2/integral2" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps
    f = chebfun2((x, y) -> x * y)
    @test abs(integral2(f) - 0) < tol
    # Integrate over a smaller domain:
    @test abs(integral2(f, [0, 1, 0, 1]) - 0.25) < tol
    f = chebfun2((x, y) -> x^2 * cos(y), [0, 3, -1, 1])
    Iexact = 9 * 2 * sin(1)
    @test abs(integral2(f) - Iexact) < tol
end
