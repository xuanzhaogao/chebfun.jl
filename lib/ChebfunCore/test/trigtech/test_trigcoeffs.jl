# Port of tests/trigtech/test_trigcoeffs.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, vscale

@testset "trigtech/trigcoeffs" begin
    pref = techPref(TrigTech)

    # Check a few simple examples.
    f = make(TrigTech, x -> 0.0, nothing, pref)
    p = trigcoeffs(f)
    @test norm(p, Inf) <= 10 * vscale(f)[1] * eps()

    f = make(TrigTech, x -> 3.0, nothing, pref)
    p = trigcoeffs(f)
    @test norm(p .- 3, Inf) < 10 * vscale(f)[1] * eps()

    # Odd tests
    f = make(TrigTech, x -> 1 + cos(pi * x), nothing, pref)
    p = trigcoeffs(f)
    @test norm(vec(p) - [0.5, 1, 0.5], Inf) < 10 * vscale(f)[1] * eps()
    p = trigcoeffs(f, 5)
    @test norm(vec(p) - [0, 0.5, 1, 0.5, 0], Inf) < 10 * vscale(f)[1] * eps()
    p = trigcoeffs(f, 1)
    @test norm(p .- 1, Inf) < 10 * vscale(f)[1] * eps()

    f = make(TrigTech, x -> 1 + exp(2 * im * pi * x) + exp(-im * pi * x), nothing, pref)
    p = trigcoeffs(f)
    @test norm(vec(p) - [0, 1, 1, 0, 1], Inf) < 10 * vscale(f)[1] * eps()
    p = trigcoeffs(f, 9)
    @test norm(vec(p) - [0, 0, 0, 1, 1, 0, 1, 0, 0], Inf) < 10 * vscale(f)[1] * eps()
    p = trigcoeffs(f, 3)
    @test norm(vec(p) - [1, 1, 0], Inf) < 10 * vscale(f)[1] * eps()

    # Even tests
    f = make(TrigTech, x -> 2 + cos(pi * x), nothing, pref)
    p = trigcoeffs(f, 2)
    @test norm(vec(p) - [1, 2], Inf) < 10 * vscale(f)[1] * eps()
    f = make(TrigTech, x -> 2 + sin(pi * x), nothing, pref)
    p = trigcoeffs(f, 2)
    @test norm(vec(p) - [0, 2], Inf) < 10 * vscale(f)[1] * eps()
    f = make(TrigTech, x -> 2 + cos(2 * pi * x), nothing, pref)
    p = trigcoeffs(f, 4)
    @test norm(vec(p) - [1, 0, 2, 0], Inf) < 10 * vscale(f)[1] * eps()

    # Verify operation for array-valued trigtech objects.
    f = make(TrigTech, x -> [3.0, 1 + cos(pi * x), 1 + exp(2 * im * pi * x) + exp(-im * pi * x)], nothing, pref)
    p = trigcoeffs(f)
    p_exact = [0 0 0
               0 0.5 1
               3 1 1
               0 0.5 0
               0 0 1]
    @test norm(vec(p) - vec(p_exact), Inf) < 10 * maximum(vscale(f) .* eps())

    p = trigcoeffs(f, 7)
    p_exact = [0 0 0
               0 0 0
               0 0.5 1
               3 1 1
               0 0.5 0
               0 0 1
               0 0 0]
    @test norm(vec(p) - vec(p_exact), Inf) < 10 * maximum(vscale(f) .* eps())

    p = trigcoeffs(f, 3)
    p_exact = [0 0.5 1
               3 1 1
               0 0.5 0]
    @test norm(vec(p) - vec(p_exact), Inf) < 10 * maximum(vscale(f) .* eps())

    p = trigcoeffs(f, 0)
    @test isempty(p)
end
