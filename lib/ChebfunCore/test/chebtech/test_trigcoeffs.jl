# Port of tests/chebtech/test_trigcoeffs.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, vscale, trigcoeffs, mnorm

@testset "chebtech/trigcoeffs" begin
    pref = techPref(ChebTech2)
    for testclass in (ChebTech1, ChebTech2)
        # Check a few simple examples.
        f = make(testclass, x -> 0.0, nothing, pref)
        p = trigcoeffs(f)
        @test mnorm(p, Inf) <= 10 * vscale(f)[1] * eps()

        f = make(testclass, x -> 3.0, nothing, pref)
        p = trigcoeffs(f)
        @test mnorm(p .- 3, Inf) < 10 * vscale(f)[1] * eps()

        f = make(testclass, x -> 1 + cos(pi * x), nothing, pref)
        p = trigcoeffs(f, 3)
        @test mnorm(p - [0.5 1 0.5]', Inf) < 10 * vscale(f)[1] * eps()
        p = trigcoeffs(f, 5)
        @test mnorm(p - [0 0.5 1 0.5 0]', Inf) < 10 * vscale(f)[1] * eps()
        p = trigcoeffs(f, 1)
        @test mnorm(p .- 1, Inf) < 10 * vscale(f)[1] * eps()

        f = make(testclass, x -> 1 + exp(2im * pi * x) + exp(-1im * pi * x), nothing, pref)
        p = trigcoeffs(f, 5)
        @test mnorm(p - [0 1 1 0 1]', Inf) < 10 * vscale(f)[1] * eps()
        p = trigcoeffs(f, 9)
        @test mnorm(p - [0 0 0 1 1 0 1 0 0]', Inf) < 10 * vscale(f)[1] * eps()
        p = trigcoeffs(f, 3)
        @test mnorm(p - [1 1 0]', Inf) < 10 * vscale(f)[1] * eps()

        # Verify operation for array-valued chebtech objects.
        f = make(testclass, x -> [3.0, 1 + cos(pi * x), 1 + exp(2im * pi * x) + exp(-1im * pi * x)],
                 nothing, pref)
        p = trigcoeffs(f, 5)
        p_exact = [0 0 0;
                   0 0.5 1;
                   3 1 1;
                   0 0.5 0;
                   0 0 1]
        @test mnorm(vec(p) - vec(p_exact), Inf) < 10 * maximum(vscale(f) * eps())

        p = trigcoeffs(f, 7)
        p_exact = [0 0 0;
                   0 0 0;
                   0 0.5 1;
                   3 1 1;
                   0 0.5 0;
                   0 0 1;
                   0 0 0]
        @test mnorm(vec(p) - vec(p_exact), Inf) < 10 * maximum(vscale(f) * eps())

        p = trigcoeffs(f, 3)
        p_exact = [0 0.5 1;
                   3 1 1;
                   0 0.5 0]
        @test mnorm(vec(p) - vec(p_exact), Inf) < 10 * maximum(vscale(f) * eps())

        p = trigcoeffs(f, 0)
        @test isempty(p)
    end
end
