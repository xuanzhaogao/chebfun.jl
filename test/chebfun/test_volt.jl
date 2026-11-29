# Port of tests/chebfun/test_volt.m
using Chebfun, Test, LinearAlgebra

@testset "chebfun/volt" begin
    pref = chebfunpref()
    K = (u, v) -> exp(-(u - v)^2)     # A simple kernel.
    f = chebfun(sin, pref)            # A simple chebfun.

    # needs core: chebfun options resampling/splitting
    @test_broken begin
        F = volt(K, f)                # Call volt().
        # Test against some V4 results:
        abs(F(0.5) - (-0.013808570536509)) < 10 * vscale(F) * eps() &&
            abs(norm(F) - 0.334612395278957) < 10 * vscale(F) * eps()
    end

    # Test 3rd input argument. (Simply make sure we don't crash!)
    # needs core: chebfun options resampling/splitting
    @test_broken begin
        F2 = volt(K, f, 1)
        true
    end
end
