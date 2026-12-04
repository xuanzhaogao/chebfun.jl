# Port of tests/deltafun/test_isequal.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using Chebfun1D: fun_constructor

@testset "deltafun/isequal" begin
    pref = chebfunpref()

    d1 = deltafun()
    d2 = deltafun()

    @test isequal(d1, []) && isequal([], d1) && isequal(d1, d2)

    f = fun_constructor(x -> exp(x))
    mag = rand(5, 5)
    loc = rand(1, 5)

    d1 = deltafun(f, MStruct(deltaMag = mag, deltaLoc = loc))
    d2 = deltafun(f, MStruct(deltaMag = mag, deltaLoc = loc))

    @test isequal(d1, d2)

    @test !isequal(d1, 0.992312341234 * d2)

    d2.deltaMag = d2.deltaMag[1:end-1, :]
    @test !isequal(d1, d2)

    d1.deltaMag = d1.deltaMag[:, 1:end-1]
    d1.deltaLoc = d1.deltaLoc[1:end-1]

    @test !isequal(d1, d2)

    f = bndfun(sin)
    d1 = deltafun(f, MStruct(deltaMag = 1, deltaLoc = 0))
    d2 = deltafun(f, MStruct(deltaMag = [1; 0], deltaLoc = 0))
    @test isequal(d1, d2)

    d1 = deltafun(f, [])
    d2 = deltafun(bndfun([]), [])

    @test !isequal(d1, d2)
end
