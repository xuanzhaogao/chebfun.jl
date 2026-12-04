# Port of tests/deltafun/test_conv.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using Chebfun1D: fun_constructor
using ChebfunCore: minandmax, conv

@testset "deltafun/conv" begin
    pref = chebfunpref()

    tol = pref.deltaPrefs.deltaTol

    d = deltafun()
    f = fun_constructor(x -> x)
    d1 = deltafun(f, [])
    d2 = deltafun(bndfun(0), MStruct(deltaMag = 1, deltaLoc = 0))

    @test isempty(conv(d, d)) && isempty(conv(d, d1)) && isempty(conv(d1, d))

    g = conv(d1, d2)
    g = g[1]
    @test maximum(abs.(minandmax(g - f)[1])) < tol

    g = conv(d1, diff(d2))
    g = g[1]
    @test maximum(abs.(minandmax(g - 1)[1])) < tol
end
