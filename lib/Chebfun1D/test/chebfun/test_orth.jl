# Port of tests/chebfun/test_orth.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra
using ChebfunCore: normest

@testset "chebfun/orth" begin
    pref = chebfunpref()

    # Check some simple examples.
    f = chebfun(x -> [sin(x), cos(x), exp(x)], [-1, 0, 1], pref)
    Q = orth(f)
    @test norm(Q' * Q - I) < 10 * vscale(Q) * eps()
    @test normest(Q * (Q \ f) - f) < 100 * vscale(f) * eps()

    f = chebfun(x -> [sin(x), cos(x), exp(1im * x)], [-1, 0, 1], pref)
    Q = orth(f)
    @test norm(Q' * Q - I) < 10 * vscale(Q) * eps()
    @test normest(Q * (Q \ f) - f) < 1e2 * vscale(f) * eps()

    # Check error conditions.
    @test try
        Q = orth(transpose(f))
        false
    catch ME
        ME.identifier == "CHEBFUN:CHEBFUN:orth:row"
    end
end
