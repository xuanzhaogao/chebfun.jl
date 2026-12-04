# Port of tests/deltafun/test_feval.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using Chebfun1D: fun_constructor
using ChebfunCore: mnorm

@testset "deltafun/feval" begin
    pref = chebfunpref()

    Random.seed!(1337)

    f = bndfun(sin)
    d = deltafun(f, MStruct(deltaMag = 1, deltaLoc = 0))
    @test isinf(feval(d, 0)) && feval(d, 0) > 0
    @test isinf(feval(-d, 0)) && feval(-d, 0) < 0

    f = fun_constructor(x -> sin(x))
    d = deltafun(f, MStruct(deltaMag = [], deltaLoc = []))
    x = rand(1, 4)
    @test mnorm(feval(f, x) - feval(d, x), Inf) == 0

    x = rand(1, 4)
    d = deltafun(f, MStruct(deltaMag = rand(1, 4), deltaLoc = x))
    @test all(isinf, feval(d, x))

    # The remaining checks use the chebfun-level functions dirac and heaviside
    # (chebfun component).
    @testset "chebfun-level (dirac / heaviside)" begin
        x = chebfun(x -> x)
        d = dirac(x - 1)
        @test isinf(feval(d, 1))
        val = feval(-d, 1)
        @test isinf(val) && val < 0
        @test isinf(feval(d, "right"))
        @test feval(d, "left") == 0
        @test feval(d, 1, "left") == 0
        @test feval(d, 0, "left") == 0
        @test feval(d, 0, "right") == 0
        d = diff(heaviside(x))
        @test isinf(feval(d, 0))
        @test feval(d, "right") == 0
        @test feval(d, "left") == 0
        @test feval(d, 0, "left") == 0
        @test feval(d, 0, "right") == 0
    end
end
