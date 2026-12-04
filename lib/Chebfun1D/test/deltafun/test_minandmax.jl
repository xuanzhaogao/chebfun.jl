# Port of tests/deltafun/test_minandmax.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using Chebfun1D: fun_constructor
using ChebfunCore: minandmax

@testset "deltafun/minandmax" begin
    pref = chebfunpref()

    tol = pref.deltaPrefs.deltaTol

    d = deltafun()
    vals, pos = minandmax(d)
    @test isempty(vals) && isempty(pos)

    f = fun_constructor(x -> exp(x))
    mag = [1 2 3 4 5;
           randn(1, 5)]
    loc = sort(rand(5))

    d = deltafun(f, MStruct(deltaMag = mag, deltaLoc = loc))
    vals, pos = minandmax(d)
    @test norm(vals[1] - exp(-1), Inf) < tol
    @test isinf(vals[2]) && vals[2] > 0
    @test norm(pos[1] - (-1), Inf) < tol
    @test norm(pos[2] - loc[1], Inf) < tol

    mag = [-1 -2 -3 -4 -5;
           rand(1, 5)]
    loc = sort(rand(5))

    d = deltafun(f, MStruct(deltaMag = mag, deltaLoc = loc))
    vals, pos = minandmax(d)
    @test isinf(vals[1]) && vals[1] < 0
    @test norm(vals[2] - exp(1), Inf) < tol
    @test norm(pos[1] - loc[1], Inf) < tol
    @test norm(pos[2] - 1, Inf) < tol

    mag = [-1 2 -3 -4 5;
           rand(1, 5)]
    loc = sort(rand(5))

    d = deltafun(f, MStruct(deltaMag = mag, deltaLoc = loc))
    vals, pos = minandmax(d)
    @test isinf(vals[1]) && vals[1] < 0
    @test isinf(vals[2]) && vals[2] > 0
    @test norm(pos[1] - loc[1], Inf) < tol
    @test norm(pos[2] - loc[2], Inf) < tol
end
