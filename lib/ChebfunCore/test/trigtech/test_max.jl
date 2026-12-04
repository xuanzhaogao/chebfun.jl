# Port of tests/trigtech/test_max.m
# (max/min/minandmax of a TRIGTECH use a chebtech1 interpolant.)
using ChebfunCore, Test
using ChebfunCore: make, techPref, vscale

@testset "trigtech/max" begin
    pref = techPref(TrigTech)

    # Spot-check the results for a given function.
    function test_spotcheck_max(fun_op, exact_max, pref)
        f = make(TrigTech, fun_op, nothing, pref)
        y, x = findmax(f)
        fx = fun_op(x[1])
        return all(abs.(y .- exact_max) .< 100 * vscale(f)[1] * eps()) &&
               all(abs(fx - exact_max) < 100 * vscale(f)[1] * eps())
    end

    # Spot-check the extrema for a few functions.
    @test test_spotcheck_max(x -> exp(-cos(2 * pi * x)), exp(1), pref)
    @test test_spotcheck_max(x -> sin(10 * pi * x), 1, pref)

    @test test_spotcheck_max(x -> exp(sin(pi * x)^100), exp(1), pref)
    @test test_spotcheck_max(x -> exp(-sin(pi * x)^100), 1, pref)

    # Approx to sign function
    @test test_spotcheck_max(x -> 4 / pi * (sin(pi * x) + 1 / 3 * sin(3 * pi * x) + 1 / 5 * sin(5 * pi * x) +
                                            1 / 7 * sin(7 * pi * x) + 1 / 9 * sin(9 * pi * x)), 1.182328208857607, pref)

    # Check operation for array-valued inputs.
    fun_op = x -> [exp(-cos(2 * pi * x)), sin(10 * pi * x), exp(-sin(pi * (x - 0.32))^100)]
    f = make(TrigTech, fun_op, nothing, pref)
    y, x = findmax(f)
    exact_max = [exp(1) 1 1]
    fx = [exp(-cos(2 * pi * x[1])) sin(10 * pi * x[2]) exp(-sin(pi * (x[3] - 0.32))^100)]
    @test all(abs.(y - exact_max) .< 100 * eps()) && all(abs.(fx - exact_max) .< 10 * eps())

    # Test for complex-valued TRIGTECH objects.
    @test test_spotcheck_max(x -> 1 + cos(pi * x) + exp(im * pi * x), 3, pref)
end
