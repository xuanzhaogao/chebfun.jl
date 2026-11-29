# Port of tests/deltafun/test_zeroDeltaFun.m
using Chebfun, Test, LinearAlgebra, Random
using Chebfun: deltafun_zeroDeltaFun

@testset "deltafun/zeroDeltaFun" begin
    pref = chebfunpref()

    dTol = pref.deltaPrefs.deltaTol

    d = deltafun_zeroDeltaFun()      # deltafun.zeroDeltaFun()
    @test iszero(d.funPart)
    @test all(d.funPart.domain .== [-1, 1])
    @test isempty(d.deltaMag)
    @test isempty(d.deltaLoc)

    d = deltafun_zeroDeltaFun([4, 5])
    @test iszero(d.funPart)
    @test all(d.funPart.domain .== [4, 5])
    @test isempty(d.deltaMag)
    @test isempty(d.deltaLoc)
end
