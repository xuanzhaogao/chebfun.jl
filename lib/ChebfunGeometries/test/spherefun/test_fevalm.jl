# Port of tests/spherefun/test_fevalm.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
using ChebfunCore: mnorm
using ChebfunMultivariate: _sa_meshgrid as meshgrid
@testset "spherefun/fevalm" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps
    Random.seed!(2016)

    # Empty spherefun
    f = spherefun()
    s = pi * (2 * rand(5) .- 1)
    t = pi / 2 * rand(5)
    B = fevalm(f, s, t)
    @test isempty(B)

    f = chebfun2((lam, th) -> cos(lam) * sin(th))
    s = pi * (2 * rand(5) .- 1)
    t = pi / 2 * rand(5)
    ss, tt = meshgrid(s, t)
    A = feval(f, ss, tt)
    B = fevalm(f, s, t)
    @test mnorm(A - B) < tol

    f = spherefun((lam, th) -> exp(-(cos(th) - 1)^2))
    s = pi * (2 * rand(5) .- 1)
    t = pi / 2 * rand(5)
    ss, tt = meshgrid(s, t)
    A = feval(f, ss, tt)
    B = fevalm(f, s, t)
    @test mnorm(A - B) < tol
end
