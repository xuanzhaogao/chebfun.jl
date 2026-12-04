# Port of tests/trigtech/test_poly.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, vscale, poly

@testset "trigtech/poly" begin
    pref = techPref(TrigTech)

    # Check a few simple examples.
    f = make(TrigTech, x -> 0.0, nothing, pref)
    p = poly(f)
    @test norm(p, Inf) <= 10 * vscale(f)[1] * eps()

    f = make(TrigTech, x -> 3.0, nothing, pref)
    p = poly(f)
    @test norm(p .- 3, Inf) < 10 * vscale(f)[1] * eps()

    f = make(TrigTech, x -> 1 + cos(pi * x), nothing, pref)
    p = poly(f)
    @test norm(p - [0.5 1 0.5], Inf) < 10 * vscale(f)[1] * eps()

    f = make(TrigTech, x -> 1 + exp(2 * im * pi * x) + exp(-im * pi * x), nothing, pref)
    p = poly(f)
    @test norm(p - [0 1 1 0 1], Inf) < 10 * vscale(f)[1] * eps()

    # Verify operation for array-valued chebtech objects.
    f = make(TrigTech, x -> [3.0, 1 + cos(pi * x), 1 + exp(2 * im * pi * x) + exp(-im * pi * x)], nothing, pref)
    p = poly(f)
    p_exact = permutedims([0 0 0
                           0 0.5 1
                           3 1 1
                           0 0.5 0
                           0 0 1])
    @test norm(vec(p) - vec(p_exact), Inf) < 10 * maximum(vscale(f) .* eps())
end
