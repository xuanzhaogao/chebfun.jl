# Port of tests/trigtech/test_roots.m
# (The real roots of a TRIGTECH are computed from a chebtech1 interpolant.)
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, vscale, msortperm

@testset "trigtech/roots" begin
    pref = techPref(TrigTech)

    # Simple test:
    @testset "real roots" begin
        f = make(TrigTech, x -> cos(5 * pi * x), nothing, pref)
        r = roots(f)
        exact = collect(-0.9:0.2:0.9)
        @test norm(r - exact, Inf) < 1e1 * length(f) * eps()

        # More complicated:
        k = 20
        f = make(TrigTech, x -> sin(sin(pi * k * x)), nothing, pref)
        r = roots(f)
        @test norm(r - collect(-k:k) / k, Inf) < length(f) * eps()

        # No real roots.
        f = make(TrigTech, x -> 3 / (5 - 4 * cos(3 * pi * x)), nothing, pref)
        r = roots(f)
        @test isempty(r)
    end

    # Test that complex roots are now allowed.
    f = make(TrigTech, x -> 2 + cos(pi * x), nothing, pref)
    r = roots(f, "complex", 1)
    @test norm(feval(f, r)) < vscale(f)[1] * eps()

    f = make(TrigTech, x -> sin(100 * pi * x))
    r1 = roots(f, "complex", 1)
    @testset "real roots (array)" begin
        r2 = roots(f)
        @test length(r1) == 200 && length(r2) >= 201
    end

    # Test an array-valued function:
    @testset "real roots (array-valued)" begin
        f = make(TrigTech, x -> [sin(pi * x), cos(pi * x)], nothing, pref)
        r = roots(f)
        r2 = [-1, 0, 1, -0.5, 0.5, NaN]
        @test all((vec(r) - r2 .< 10 * length(f) * eps()) .| isnan.(r2))
    end

    f = make(TrigTech, x -> [cos(2 * pi * x), sin(pi * x)], nothing, pref)
    r = roots(f, "complex", 1)
    r = vec(r)
    id = sortperm(real.(r))
    r = r[id]
    r2 = [-0.75, -0.25, 0, 0.25, 0.75, 1, NaN, NaN]
    @test all((abs.(r - sort(r2)) .< 1e1 * length(f) * eps()) .| isnan.(r2))
end
