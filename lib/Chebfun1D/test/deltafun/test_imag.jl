# Port of tests/deltafun/test_imag.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using Chebfun1D: fun_constructor

@testset "deltafun/imag" begin
    pref = chebfunpref()

    d = deltafun()
    @test isempty(imag(d))

    f = bndfun(sin)
    d = deltafun(f, MStruct(deltaMag = 1, deltaLoc = 0))
    @test !(imag(d) isa DeltaFun)
    h = imag(1im * d)
    @test h isa DeltaFun
    @test all(h.deltaMag .== 1)

    f = fun_constructor(x -> exp(x), MStruct(domain = [-1, 1]))
    A = rand(4, 4)
    B = rand(4, 4)
    d = deltafun(f, MStruct(deltaMag = A + 1im * B, deltaLoc = [-0.5, -0.25, 0, 1]))
    h = imag(d)
    @test all(h.deltaMag .== B)
end
