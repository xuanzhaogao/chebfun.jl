# Port of tests/chebfun/test_realsqrt.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using Chebfun1D: realsqrt

@testset "chebfun/realsqrt" begin
    pref = chebfunpref()

    # MATLAB try/catch checking ME.identifier.
    function throws_id(fn, id)
        try
            fn()
            return false
        catch ME
            ME isa ChebfunError || rethrow()     # (show unexpected errors)
            return ME.identifier == id
        end
    end
    errid = "CHEBFUN:CHEBFUN:realsqrt:complexRes"

    ## These should fail:
    x = chebfun(x -> x, pref)     # (MATLAB: chebfun('x', pref))
    @test throws_id(() -> realsqrt(x), errid)                    # pass(1)
    @test throws_id(() -> realsqrt(im * abs(x)), errid)          # pass(2)

    ## These should pass:
    @test (realsqrt(x .^ 2); true)                               # pass(3)
    @test (realsqrt(abs(x)); true)                               # pass(4)

    ## Test array-valued:
    X = [x x]
    @test throws_id(() -> realsqrt(im * X), errid)               # pass(5)
    @test throws_id(() -> realsqrt(X), errid)                    # pass(6)
    @test (realsqrt(X .^ 2); true)                               # pass(7)
    @test (realsqrt(abs(X)); true)                               # pass(8)
end
