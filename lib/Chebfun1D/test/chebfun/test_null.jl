# Port of tests/chebfun/test_null.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra
using ChebfunCore: normest

@testset "chebfun/null" begin
    pref = chebfunpref()

    # Check some simple examples.
    f = chebfun(x -> [sin(x), cos(x), exp(x)], [-1, 0, 1], pref)
    Z = null(f)
    @test isempty(Z)

    f = chebfun(x -> [sin(x), cos(x), exp(1im * x)], [-1, 0, 1], pref)
    Z = null(f)
    @test size(Z) == (3, 1)
    @test abs(first(Z' * Z) - 1) < 10 * vscale(f) * eps()
    @test normest(f * Z) < 10 * vscale(f) * eps()

    # Check error conditions.
    @test try
        Q = null(transpose(f))
        false
    catch ME
        ME.identifier == "CHEBFUN:CHEBFUN:null:row"
    end
end
