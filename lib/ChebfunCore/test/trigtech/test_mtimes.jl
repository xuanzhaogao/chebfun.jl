# Port of tests/trigtech/test_mtimes.m
using ChebfunCore, Test, LinearAlgebra, Random
using ChebfunCore: make, techPref, vscale, evalop

@testset "trigtech/mtimes" begin
    pref = techPref(TrigTech)
    errmsg = f -> try
        f(); ("", "")
    catch e
        e isa ChebfunError ? (e.identifier, e.message) : ("", sprint(showerror, e))
    end

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    # A random number to use as an arbitrary scalar multiplier.
    alpha = randn() + im * randn()

    # Check operation in the face of empty arguments.
    f = make(TrigTech, x -> sin(10 * pi * x), nothing, pref)
    g = make(TrigTech)
    @test isempty(f * []) && isempty([] * f) && isempty(2 * g) && isempty(g * 2)

    # Check operation for scalar TRIGTECH objects.
    f = make(TrigTech, x -> sin(10 * pi * x), nothing, pref)
    g1 = alpha * f
    g2 = f * alpha
    @test isequal(g1, g2)
    g_exact = x -> alpha * sin(10 * pi * x)
    @test norm(feval(g1, x) - g_exact.(x), Inf) < 100 * vscale(g1)[1] * eps()

    g = 0 * f
    @test all(g.coeffs .== 0)

    # Check operation for array-valued TRIGTECH objects.
    f = make(TrigTech, x -> [sin(10 * pi * x), cos(20 * pi * x), cos(sin(pi * x))], nothing, pref)
    g1 = alpha * f
    g2 = f * alpha
    @test isequal(g1, g2)
    g_exact = x -> alpha * [sin(10 * pi * x), cos(20 * pi * x), cos(sin(pi * x))]
    err = abs.(feval(g1, x) - evalop(g_exact, x))
    @test maximum(err) < 100 * maximum(vscale(g1) .* eps())

    g = 0 * f
    @test all(g.coeffs .== 0)

    A = randn(3, 3)
    g = f * A
    g_exact = x -> evalop(x -> [sin(10 * pi * x), cos(20 * pi * x), cos(sin(pi * x))], x) * A
    err = abs.(feval(g, x) - g_exact(x))
    @test maximum(err) < 100 * maximum(vscale(g) .* eps())

    f = make(TrigTech, x -> [exp(im * 11 * pi * x), cos(20 * pi * x), cos(sin(pi * x))], nothing, pref)
    g = f * A
    g_exact = x -> evalop(x -> [exp(im * 11 * pi * x), cos(20 * pi * x), cos(sin(pi * x))], x) * A
    err = abs.(feval(g, x) - g_exact(x))
    @test maximum(err) < 100 * maximum(vscale(g) .* eps())

    f = make(TrigTech, x -> [exp(im * 11 * pi * x), cos(20 * pi * x), cos(sin(pi * x))], nothing, pref)
    A = randn(3, 3) + im * randn(3, 3)
    g = f * A
    g_exact = x -> evalop(x -> [exp(im * 11 * pi * x), cos(20 * pi * x), cos(sin(pi * x))], x) * A
    err = abs.(feval(g, x) - g_exact(x))
    @test maximum(err) < 100 * maximum(vscale(g) .* eps())

    # Verify error handling and corner cases.

    # Multiply non-scalar double and TRIGTECH.
    f = make(TrigTech, x -> exp(cos(pi * x)))
    @test errmsg(() -> [1 2 3] * f) == ("CHEBFUN:TRIGTECH:mtimes:size", "Inner matrix dimensions must agree.")

    # Multiply TRIGTECH and non-scalar double with mismatching dimensions.
    f = make(TrigTech, x -> [sin(10 * pi * x), cos(20 * pi * x)])
    @test errmsg(() -> f * [1; 2; 3]) == ("CHEBFUN:TRIGTECH:mtimes:size2", "Inner matrix dimensions must agree.")

    # Using * for multiplication of two TRIGTECH objects.
    g = make(TrigTech, x -> cos(20 * pi * x))
    @test errmsg(() -> f * g)[2] == "Use .* to multiply TRIGTECH objects."

    # Using * to multiply a TRIGTECH and something else.
    @test errmsg(() -> f * UInt8(128))[2] == "mtimes does not know how to multiply a TRIGTECH and a uint8."
end
