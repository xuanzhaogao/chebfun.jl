# Port of tests/diskfun/test_fevalm.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
using ChebfunMultivariate: _sa_meshgrid as meshgrid
@testset "diskfun/fevalm" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps
    Random.seed!(2016)
    # Check empty diskfun:
    f = diskfun()
    t = pi .* (2 .* rand(5) .- 1)
    r = 2 .* rand(5) .- 1
    B = fevalm(f, t, r)
    @test isempty(B)
    # Check rank 1 diskfun:
    f = diskfun((t, r) -> r * sin(t), "polar")
    t = pi .* (2 .* rand(5) .- 1)
    r = rand(5)
    tt, rr = meshgrid(t, r)
    A = feval(f, tt, rr, "polar")
    B = fevalm(f, t, r)
    @test opnorm(A - B) < tol
    # Check essentially one dimensional function:
    f = diskfun((t, r) -> exp(-r^2), "polar")
    t = pi .* (2 .* rand(5) .- 1)
    r = rand(5)
    tt, rr = meshgrid(t, r)
    A = feval(f, tt, rr, "polar")
    B = fevalm(f, t, r)
    @test opnorm(A - B) < tol
end
