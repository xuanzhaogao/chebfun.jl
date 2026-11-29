# Port of tests/chebfun/test_fred.m
using Chebfun, Test, LinearAlgebra

@testset "chebfun/fred" begin
    pref = chebfunpref()
    K = (u, v) -> exp(-(u - v)^2)     # A simple kernel.
    f = chebfun(sin, pref)            # A simple chebfun.

    # needs core: chebfun options resampling/splitting
    @test_broken begin
        F = fred(K, f)                # Call fred().
        # Test against some V4 results:
        abs(F(0.5) - 0.293968048825243) < 1e1 * vscale(F) * eps() &&
            abs(norm(F) - 0.392002900508830) < 1e1 * vscale(F) * eps()
    end

    # Test 3rd input argument. (Simply make sure we don't crash!)
    # needs core: chebfun options resampling/splitting
    @test_broken begin
        F2 = fred(K, f, 1)
        true
    end
end
