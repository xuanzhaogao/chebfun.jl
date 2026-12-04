using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_mean.m
@testset "chebfun2/mean" begin
    pref = chebfunpref()
    tol = pref.cheb2Prefs.chebfun2eps
    f = chebfun2((x, y) -> sin((x - 0.1) * y))
    @test abs(mean2(f) - sum2(f) / 4) < tol
    f = chebfun2((x, y) -> sin((x - 0.1) * y), [-2, 3, -1, 4])
    @test abs(mean2(f) - sum2(f) / 25) < tol
    @test norm(mean(f, 1) - sum(f, 1) / 5) < tol
    @test norm(mean(f, 2) - sum(f, 2) / 5) < tol
end
