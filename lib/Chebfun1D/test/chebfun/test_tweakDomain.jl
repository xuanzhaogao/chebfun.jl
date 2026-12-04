# Port of tests/chebfun/test_tweakDomain.m
using ChebfunCore, Chebfun1D, Test

@testset "chebfun/tweakDomain" begin
    pref = chebfunpref()

    function test(df, dg, pref)
        # Make dummy CHEBFUN objects with the given domains
        f = chebfun(1, df, pref)
        g = chebfun(1, dg, pref)
        # Tweak their domains
        f, g, j, k = tweakDomain(f, g)
        return f.domain, g.domain, j, k
    end

    # Tweak left endpoint:
    df, dg, j, k = test([-1 + eps(), 1], [-1, 1], pref)
    @test all(df .== dg) && j == [1] && k == [1]

    # Tweak right endpoint:
    df, dg, j, k = test([-1, 1], [-1, 1 + eps()], pref)
    @test all(df .== dg) && j == [2] && k == [2]

    # Tweak a midpoint:
    df, dg, j, k = test([-1, 0, 1], [-1, eps(), 1], pref)
    @test all(df .== dg) && j == [2] && k == [2]

    # Not all points are tweaked:
    df, dg, j, k = test([-1, -0.5, 0, 0.5, 1], [-1, eps(), 1], pref)
    @test all(dg .== [-1, 0, 1]) && j == [3] && k == [2]

    # Test not moving to an integer:
    df, dg, j, k = test([-1, 0.5 + eps(), 1], [-1, 0.5 - eps(), 1], pref)
    @test all(df .== dg) && j == [2] && k == [2]

    # Test multiple tweaks:
    a = [-1 - eps(), -0.5, -0.2 + eps(), eps(), 0.4, 0.7, 1]
    b = [-1, -0.2 + eps(), eps(), 0.4 + 2 * eps(), 0.5, 1 + eps()]
    df, dg, j, k = test(a, b, pref)
    df2 = [-1, -0.5, -0.2 + eps(), eps(), 0.4 + eps(), 0.7, 1]
    dg2 = [-1, -0.2 + eps(), eps(), 0.4 + eps(), 0.5, 1]
    @test all(df .== df2) && all(dg .== dg2) && all(j .== [1, 5, 7]) && all(k .== [1, 4, 6])
end
