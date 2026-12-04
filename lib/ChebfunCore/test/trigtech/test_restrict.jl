# Port of tests/trigtech/test_restrict.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, vscale, _trigtech_mlinspace

@testset "trigtech/restrict" begin
    pref = techPref(TrigTech)
    errid = f -> try
        f(); ""
    catch e
        e isa ChebfunError ? e.identifier : sprint(showerror, e)
    end

    # Spot-check restriction of a given function to a given subinterval.
    function test_spotcheck_restrict(fun_op, subint, pref)
        # Perform restriction.
        f = make(TrigTech, fun_op, nothing, pref)
        g = restrict(f, subint)

        # Construct mapping from restricted subinterval to [-1, 1].
        a = subint[1]
        b = subint[2]
        map = t -> (2 / (b - a)) * (t - a) - 1

        # Sample on a grid of 100 points and check for accuracy.
        x = _trigtech_mlinspace(a, b, 100)
        y_exact = fun_op.(x)
        y_approx = feval(g, map.(x))

        return norm(y_exact - y_approx, Inf) < 100 * maximum(vscale(g) .* eps())
    end

    # Check behavior for empty inputs.
    f = make(TrigTech)
    f = restrict(f, [-0.5, 0.5])
    @test isempty(f)

    # Check behaviour for non-subinterval inputs.
    f = make(TrigTech, x -> sin(2 * pi * x), nothing, pref)
    g = restrict(f, [-1, 1])
    @test isequal(f, g)

    @test errid(() -> restrict(f, [-1, 3])) == "TRIGTECH:restrict:badinterval"
    @test errid(() -> restrict(f, [-2, 1])) == "TRIGTECH:restrict:badinterval"
    @test errid(() -> restrict(f, [-1, -0.25, 0.3, 0.1, 1])) == "TRIGTECH:restrict:badinterval"

    # Spot-check a few functions
    @test test_spotcheck_restrict(x -> sin(2 * pi * x) - 1, [-0.5, 0.5], pref)
    @test test_spotcheck_restrict(x -> 3 / (5 - 4 * cos(2 * pi * x)), [-0.5, 0.5], pref)
    @test test_spotcheck_restrict(x -> cos(4 * pi * x), [-0.25, 0.25], pref)

    # Check multiple subinterval restriction.
    f = make(TrigTech, x -> sin(4 * pi * x), nothing, pref)
    @test errid(() -> restrict(f, [-1, -0.5, 0, 0.5])) == "CHEBFUN:TRIGTECH:restrict:multIntervals"
    h1 = restrict(f, [-1, -0.5])
    h2 = restrict(f, [0, 0.5])
    g = make(TrigTech, x -> -sin(pi * x), nothing, pref)
    x = _trigtech_mlinspace(-1.0, 1.0, 100)
    err1 = norm(feval(g - h1, x), Inf)
    err2 = norm(feval(g - h2, x), Inf)
    @test err1 + err2 < 10 * eps()
end
