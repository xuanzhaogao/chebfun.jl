# Port of tests/chebfun/test_doubleLength.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: ChebfunError

@testset "chebfun/doubleLength" begin
    # Get preferences:
    pref = chebfunpref()

    # Test that the length doubles.
    f = chebfun(sin, pref)
    g = chebfun(sin, "doubleLength", pref)
    @test 2 * length(f) - 1 == length(g)

    # Test on array-valued chebfuns.
    f = chebfun(x -> [sin(x), tanh(x)], pref)
    g = chebfun(x -> [sin(x), tanh(x)], "doubleLength", pref)
    @test 2 * length(f) - 1 == length(g)

    # Test construction from values.
    f = chebfun([3, 2, 1], "doublelength")
    @test length(f) == 5

    # Test construction from coefficients.
    f = chebfun([3, 2, 1], "coeffs", "doublelength")
    @test length(f) == 5

    # Test trig.
    f = chebfun(x -> exp(sin(pi * x)))
    g = chebfun(x -> exp(sin(pi * x)), "doublelength")
    @test length(g) == 2 * length(f) - 1

    # Test that there is an error when splitting is combined with
    # doubleLength.
    pass6 = false
    try
        f = chebfun(sign, "doubleLength", "splitting", "on")
    catch ME
        if ME isa ChebfunError && lowercase(ME.identifier) ==
           lowercase("CHEBFUN:CHEBFUN:parseInputs:doubleLengthSplitting")
            pass6 = true
        end
    end
    @test pass6

    # Test that there is an error when doubleLength is used with breakpoints.
    pass7 = false
    try
        f = chebfun(exp, [0, 0.2, 1], "doubleLength")
    catch ME
        if ME isa ChebfunError && lowercase(ME.identifier) ==
           lowercase("CHEBFUN:CHEBFUN:parseInputs:doubleLengthBreakpoints")
            pass7 = true
        end
    end
    @test pass7
end
