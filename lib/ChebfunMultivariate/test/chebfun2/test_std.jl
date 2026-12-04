using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_std.m
@testset "chebfun2/std" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb2Prefs.chebfun2eps
    f1 = chebfun2((x, y) -> y^2 + x) # f1 has y-std equal to sqrt(4/45).
    f2 = chebfun2((x, y) -> x^2 + y) # f2 has x-std equal to sqrt(4/45).
    exact = chebfun(x -> sqrt(4 / 45))
    s1 = std(f1)
    ss1 = std(f1, [], 1)
    s2 = std(f2, [], 2)
    @test norm(s1 - exact) < tol
    @test norm(ss1 - exact) < tol
    @test norm(s2 - exact) < tol
end
