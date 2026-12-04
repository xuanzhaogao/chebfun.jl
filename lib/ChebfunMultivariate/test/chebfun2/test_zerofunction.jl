using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_zerofunction.m
@testset "chebfun2/zerofunction" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps
    # construction
    f = chebfun2(0)
    f = chebfun2(x -> 0 * x)
    f = chebfun2(0, [-2, 2, -3, 3])
    # adding together a 0 chebfun2.
    f = chebfun2(0)
    g = chebfun2((x, y) -> cos(x * y))
    @test abs(norm(g + f) - norm(g)) < tol
    v = abs(f(pi / 6, pi / 6))
    v = v + abs(length(f))
    v = v + abs(rank(f))
    @test v == 1
    v = abs(norm(sum(f)))
    v = v + abs(integral2(f))
    v = v + abs(norm(diff(f)))
    v = v + abs(norm(diff(f, 1, 1)))
    v = v + sum(abs.(svdvals(f)))
    @test v == 0
    # evaluation on an array.
    r = rand(10, 8)
    v = f(r, r)
    @test all(size(v) .== size(r))
    f = chebfun2(zeros(5, 4))
    @test opnorm(coeffs2(f) - zeros(5, 4)) == 0
    f = chebfun2(0)
    C, D, R = coeffs2(f, 11, 13; nargout = 3)
    @test norm(C - zeros(11, 1)) == 0 && norm(D .- 1) == 0 && norm(R - zeros(13, 1)) == 0
end
