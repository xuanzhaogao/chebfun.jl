# Port of tests/chebfun/test_realpow.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using Chebfun1D: realpow

@testset "chebfun/realpow" begin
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
    errid = "CHEBFUN:CHEBFUN:realpow:complexRes"

    ## These should fail:
    x = chebfun(x -> x, pref)     # (MATLAB: chebfun('x', pref))
    @test throws_id(() -> realpow(x, 1 / 3), errid)              # pass(1)
    @test throws_id(() -> realpow(im * abs(x), 3), errid)        # pass(2)

    ## These should pass:
    @test (realpow(x, 1); true)                                  # pass(3)
    @test (realpow(im * x, 0); true)                             # pass(4)

    ## Test array-valued:
    X = [x x]
    @test throws_id(() -> realpow(im * X, 3), errid)             # pass(5)
    @test throws_id(() -> realpow(X, 0.42), errid)               # pass(6)
    @test (realpow(X, 1); true)                                  # pass(7)
    @test (realpow(im * X, 0); true)                             # pass(8)
end
