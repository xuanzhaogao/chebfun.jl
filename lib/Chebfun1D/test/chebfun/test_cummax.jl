# Port of tests/chebfun/test_cummax.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using Chebfun1D: cummax

@testset "chebfun/cummax" begin
    # Check operation in the general case
    f = chebfun(x -> exp(x) * sin(10 * x))     # (MATLAB: chebfun('exp(x)*sin(10*x)'))
    g = cummax(f)
    @test abs(minimum(g - f)) < 10 * vscale(f) * eps()          # pass(1)
    @test abs(maximum(g) - maximum(f)) < 10 * vscale(f) * eps() # pass(2)

    # Check the output on an increasing function
    f = chebfun(x -> exp(x))
    g = cummax(f)
    @test abs(maximum(f - g)) < 10 * vscale(f) * eps()          # pass(3)

    # Check the behavior on a row chebfun
    f = f'
    g = cummax(f)
    @test abs(maximum(f - g)) < 10 * vscale(f) * eps()          # pass(4)

    # Check error condition
    x = chebfun(x -> x)
    f = [x x .^ 2]
    @test try
        cummax(f)
        false
    catch ME
        ME isa ChebfunError || rethrow()     # (show unexpected errors)
        ME.identifier == "CHEBFUN:CHEBFUN:cummax:quasi"
    end
    # (pass(5): the @test try ... end above)
end
