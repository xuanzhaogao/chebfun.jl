using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_transpose.m
@testset "chebfun2/transpose" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps
    # symmetric function:
    f = chebfun2((x, y) -> cos(x * y))
    @test norm(f - f') < tol
    @test norm(f - transpose(f)) < tol
    f = chebfun2((x, y) -> cos(x * y) + x, [-3, 4, -1, 0])
    g = chebfun2((x, y) -> cos(x * y) + y, [-1, 0, -3, 4])
    @test norm(f' - g) < tol
    @test norm(transpose(f) - g) < tol
    f = chebfun2((x, y) -> cos(x * y) + im * x, [-3, 4, -1, 0])
    g1 = chebfun2((x, y) -> cos(x * y) - im * y, [-1, 0, -3, 4])
    g2 = chebfun2((x, y) -> cos(x * y) + im * y, [-1, 0, -3, 4])
    @test norm(f' - g1) < tol
    @test norm(transpose(f) - g2) < tol
    # unsymmetric domains
    f = chebfun2((x, y) -> x, [0, 1, 2, 3])
    g = f'
    @test norm(f.domain - g.domain[[3, 4, 1, 2]]) == 0
end
