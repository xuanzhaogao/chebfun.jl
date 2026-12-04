# Port of tests/deltafun/test_anyDelta.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using Chebfun1D: fun_constructor

@testset "deltafun/anyDelta" begin
    pref = chebfunpref()

    d = deltafun()
    @test !anyDelta(d)

    f = fun_constructor(x -> exp(x))
    mag = rand(5, 5)
    loc = rand(1, 5)
    d = deltafun(f, MStruct(deltaMag = mag, deltaLoc = loc))
    @test anyDelta(d)

    d = deltafun(f, MStruct(deltaMag = 1, deltaLoc = 0))
    @test anyDelta(d)

    deltaTol = pref.deltaPrefs.deltaTol
    d = deltafun(f, MStruct(deltaMag = deltaTol / 2, deltaLoc = 0))
    @test !anyDelta(d)

    d = deltafun(f, MStruct(deltaMag = [], deltaLoc = []))
    @test !anyDelta(d)
end
