# Port of tests/deltafun/test_sum.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using Chebfun1D: fun_constructor

@testset "deltafun/sum" begin
    pref = chebfunpref()

    # Get the tolerance:
    tol = pref.deltaPrefs.deltaTol

    d = deltafun()

    @test sum(d) == 0

    f = fun_constructor(x -> exp(x))
    mag = rand(5, 5)
    loc = rand(1, 5)

    d = deltafun(f, MStruct(deltaMag = mag, deltaLoc = loc))

    @test norm(sum(d) .- (exp(1) - exp(-1) + sum(mag[1, :])), Inf) < tol

    f = fun_constructor(x -> sin(pi * x))
    d = deltafun(f, MStruct(deltaMag = [-1 1], deltaLoc = [-1, 1]))
    @test norm(sum(d) .- 0, Inf) < tol
end
