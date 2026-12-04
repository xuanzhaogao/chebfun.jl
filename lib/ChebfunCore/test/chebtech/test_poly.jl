# Port of tests/chebtech/test_poly.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, vscale, poly, mnorm

@testset "chebtech/poly" begin
    pref = techPref(ChebTech2)
    for testclass in (ChebTech1, ChebTech2)
        # Check a few simple examples.

        f = make(testclass, x -> 0.0, nothing, pref)
        p = poly(f)
        @test mnorm(p, Inf) <= 10 * vscale(f)[1] * eps()

        f = make(testclass, x -> 3.0, nothing, pref)
        p = poly(f)
        @test mnorm(p .- 3, Inf) < 10 * vscale(f)[1] * eps()

        f = make(testclass, x -> 6.4 * x - 3im, nothing, pref)
        p = poly(f)
        @test mnorm(p - [6.4 -3im], Inf) < 10 * vscale(f)[1] * eps()

        f = make(testclass, x -> 2im * x^5 - 3.2 * x^4 + 2 * x^2 - (1.2 + 3im), nothing, pref)
        p = poly(f)
        @test mnorm(p - [2im -3.2 0 2 0 -(1.2 + 3im)], Inf) < 10 * vscale(f)[1] * eps()

        # Verify operation for array-valued chebtech objects.

        f = make(testclass, x -> [3.0, 6.4 * x - 3im, 4 * x^2 - 2im * x + 3.7], nothing, pref)
        p = poly(f)
        p_exact = [0 0 3;
                   0 6.4 -3im;
                   4 -2im 3.7]
        @test mnorm(vec(p) - vec(p_exact), Inf) < 10 * maximum(vscale(f) * eps())
    end
end
