# Port of tests/chebfun/test_cummin.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using Chebfun1D: cummin

@testset "chebfun/cummin" begin
    # Check operation in the general case
    f = chebfun(x -> exp(x) * sin(10 * x))     # (MATLAB: chebfun('exp(x)*sin(10*x)'))
    g = cummin(f)
    @test abs(minimum(f - g)) < 10 * vscale(f) * eps()          # pass(1)
    @test abs(minimum(f) - minimum(g)) < 10 * vscale(f) * eps() # pass(2)

    # Check the output on a decreasing function
    f = chebfun(x -> exp(1 / (x + 2)))
    g = cummin(f)
    @test abs(maximum(f - g)) < 10 * vscale(f) * eps()          # pass(3)

    # Check the behavior on a row chebfun
    f = f'
    g = cummin(f)
    @test abs(maximum(f - g)) < 10 * vscale(f) * eps()          # pass(4)

    # Check error condition
    x = chebfun(x -> x)
    f = [x x .^ 2]
    @test try
        cummin(f)
        false
    catch ME
        ME isa ChebfunError || rethrow()     # (show unexpected errors)
        ME.identifier == "CHEBFUN:CHEBFUN:cummin:quasi"
    end
    # (pass(5): the @test try ... end above)
end
