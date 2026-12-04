# Port of tests/deltafun/test_isempty.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random

@testset "deltafun/isempty" begin
    pref = chebfunpref()

    d = deltafun()
    @test isempty(d)

    f = bndfun([])
    d = deltafun(f)
    @test isempty(d)

    d = deltafun(f, [])
    @test isempty(d)

    d = deltafun(f, MStruct(deltaMag = [], deltaLoc = []))
    @test isempty(d)
end
