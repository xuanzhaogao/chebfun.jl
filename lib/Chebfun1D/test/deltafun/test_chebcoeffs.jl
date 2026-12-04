# Port of tests/deltafun/test_chebcoeffs.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using Chebfun1D: fun_constructor
using ChebfunCore: chebcoeffs

@testset "deltafun/chebcoeffs" begin
    pref = chebfunpref()

    a = -4; b = 4

    f = fun_constructor(x -> sin(x), MStruct(domain = [a, b]))
    mag = 0.9 * (a .+ (b - a) * rand(3, 3))
    loc = 0.9 * (a .+ (b - a) * rand(1, 3))

    df = deltafun(f, MStruct(deltaMag = mag, deltaLoc = loc))

    @test all(chebcoeffs(f) .== chebcoeffs(df))
end
