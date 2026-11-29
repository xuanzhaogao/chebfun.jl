# Port of tests/deltafun/test_iszero.m
using Chebfun, Test, LinearAlgebra, Random
using Chebfun: fun_constructor

@testset "deltafun/iszero" begin
    pref = chebfunpref()

    d1 = deltafun()
    d2 = deltafun(fun_constructor(0), [])

    @test iszero(d1) && iszero(d2)

    f = fun_constructor(x -> exp(x))
    mag = rand(5, 5)
    loc = rand(1, 5)
    d = deltafun(f, MStruct(deltaMag = mag, deltaLoc = loc))
    @test !iszero(d)
end
