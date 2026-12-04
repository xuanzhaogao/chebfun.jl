using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_fevalm.m
@testset "chebfun2/fevalm" begin
    pref = chebfunpref()
    Random.seed!(2016)
    tol = 100 * pref.cheb2Prefs.chebfun2eps
    # Check empty chebfun2:
    f = chebfun2()
    s = 2 * rand(5) .- 1
    t = 2 * rand(5) .- 1
    B = fevalm(f, s, t)
    @test isempty(B)
    # Check symmetric function:
    f = chebfun2((x, y) -> cos(x * y))
    s = 2 * rand(5) .- 1
    t = 2 * rand(5) .- 1
    ss, tt = meshgrid(s, t)
    A = feval(f, ss, tt)
    B = fevalm(f, s, t)
    @test opnorm(A - B) < tol
    # Check essentially one dimensional function:
    f = chebfun2((x, y) -> cos(y - 0.1))
    s = 2 * rand(5) .- 1
    t = 2 * rand(5) .- 1
    ss, tt = meshgrid(s, t)
    A = feval(f, ss, tt)
    B = fevalm(f, s, t)
    @test opnorm(A - B) < tol
    # Check complex-valued function:
    f = chebfun2(z -> cos(z))
    s = 2 * rand(6) .- 1
    t = 2 * rand(6) .- 1
    ss, tt = meshgrid(s, t)
    A = feval(f, ss, tt)
    B = fevalm(f, s, t)
    @test opnorm(A - B) < tol
end
