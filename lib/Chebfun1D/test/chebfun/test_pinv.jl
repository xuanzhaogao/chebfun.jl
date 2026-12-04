# Port of tests/chebfun/test_pinv.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra
using ChebfunCore: normest

@testset "chebfun/pinv" begin
    pref = chebfunpref()

    # Check a few simple examples.
    f = chebfun(x -> [sin(x), cos(x), exp(x)], [-1, -0.5, 0, 0.5, 1], pref)
    g = pinv(f)
    @test normest(f * (g * f) - f) < 1e2 * vscale(f) * eps()

    @test normest((g * f) * g - g) < 1e2 * vscale(f) * eps()

    f = chebfun(x -> [sin(x), cos(x), exp(1im * x)], [-1, -0.5, 0, 0.5, 1], pref)
    g = pinv(f)
    @test normest(f * (g * f) - f) < 1e2 * vscale(f) * eps()

    @test normest((g * f) * g - g) < 10 * vscale(f) * eps()

    # Check error conditions.
    @test try
        g = pinv(transpose(f))
        false
    catch ME
        ME.identifier == "CHEBFUN:CHEBFUN:pinv:row"
    end
end
