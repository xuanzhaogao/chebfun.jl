# Port of tests/trigtech/test_mrdivide.m
using ChebfunCore, Test, LinearAlgebra, Random
using ChebfunCore: make, techPref, vscale, evalop, mnorm

@testset "trigtech/mrdivide" begin
    pref = techPref(TrigTech)
    errid = f -> try
        f(); ""
    catch e
        e isa ChebfunError ? e.identifier : sprint(showerror, e)
    end

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    # Random number to use as a scalar constant.
    alpha = -0.194758928283640 + 0.075474485412665im

    # Check division of a TRIGTECH object by a numeric array.
    f_op = x -> [exp(sin(pi * x)), 3 / (4 - cos(pi * x))]
    f = make(TrigTech, f_op, nothing, pref)
    @test isnan(f / 0)

    g = f / alpha
    g_exact = x -> f_op(x) ./ alpha
    @test mnorm(feval(g, x) - evalop(g_exact, x), Inf) < 50 * maximum(vscale(g) .* eps())

    # A "least-squares" case where the solution is obvious.
    II = Matrix(1.0I, 2, 2)
    g = f / II
    err = g * II - f
    @test maximum(abs.(feval(err, x))) < 10 * maximum(vscale(g) .* eps())

    # A less trivial least-squares case for which we still know the answer.
    A = [1 1]
    g = f / A
    g_exact = x -> (exp(sin(pi * x)) + 3 / (4 - cos(pi * x))) / 2
    @test mnorm(feval(g, x) - evalop(g_exact, x), Inf) < 1e2 * maximum(vscale(g) .* eps())

    # Check division of a numeric array by a TRIGTECH object.
    f = make(TrigTech, x -> cos(sin(pi * x)))
    g = alpha / f
    @test abs(innerProduct(f, g)[1] - alpha) < 10 * maximum(vscale(g) .* eps())

    f = make(TrigTech, x -> [sin(2 * pi * x), cos(2 * pi * x)])
    g = [1 1] / f
    g_exact = x -> (sin(2 * pi * x) + cos(2 * pi * x))
    @test mnorm(feval(g, x) - evalop(g_exact, x), Inf) < 10 * maximum(vscale(g) .* eps())

    # Check error conditions.

    # Catch dimension mismatch errors.
    @test errid(() -> f / [1 2 3]) == "CHEBFUN:TRIGTECH:mrdivide:size"

    # Can't do f/g if both f and g are trigtech objects.
    f = make(TrigTech, x -> sin(pi * x))
    g = make(TrigTech, x -> cos(pi * x))
    @test errid(() -> f / g) == "CHEBFUN:TRIGTECH:mrdivide:trigtechDivTrigtech"

    # Can't call mrdivide on a TRIGTECH and a non-TRIGTECH or non-double
    # object.
    f = make(TrigTech, x -> sin(x))
    @test errid(() -> f / true) == "CHEBFUN:TRIGTECH:mrdivide:badArg"
end
