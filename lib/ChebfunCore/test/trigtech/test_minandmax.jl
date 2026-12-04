# Port of tests/trigtech/test_minandmax.m
# (minandmax of a TRIGTECH uses a chebtech1 interpolant.)
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, vscale, evalop

@testset "trigtech/minandmax" begin
    pref = techPref(TrigTech)

    # Spot-check the results for a given function.
    function test_spotcheck_minmax(fun_op, exact_min, exact_max, pref)
        f = make(TrigTech, fun_op, nothing, pref)
        y, x = minandmax(f)
        y_exact = [exact_min; exact_max]
        fx = fun_op.(vec(x))
        return (maximum(abs.(vec(y) - y_exact)) < 100 * vscale(f)[1] * eps()) &&
               (maximum(abs.(fx - y_exact)) < 10 * vscale(f)[1] * eps())
    end

    # Spot-check the extrema for a few functions.
    @test test_spotcheck_minmax(x -> exp(-cos(2 * pi * x)), exp(-1), exp(1), pref)
    @test test_spotcheck_minmax(x -> sin(10 * pi * x), -1, 1, pref)
    @test test_spotcheck_minmax(x -> exp(sin(pi * x)^100), 1, exp(1), pref)
    @test test_spotcheck_minmax(x -> exp(-sin(pi * x)^100), exp(-1), 1, pref)
    @test test_spotcheck_minmax(x -> 4 / pi * (sin(pi * x) + 1 / 3 * sin(3 * pi * x) + 1 / 5 * sin(5 * pi * x) +
                                               1 / 7 * sin(7 * pi * x) + 1 / 9 * sin(9 * pi * x)),
                                -1.182328208857607, 1.182328208857607, pref)

    # Check operation for array-valued inputs.
    fun_op = x -> [exp(-cos(2 * pi * x)), sin(10 * pi * x), exp(-sin(pi * (x - 0.32))^100)]
    f = make(TrigTech, fun_op, nothing, pref)
    y, x = minandmax(f)
    y_exact = [exp(-1) -1 exp(-1)
               exp(1) 1 1]
    pass6 = all(abs.(vec(y) - vec(y_exact)) .< 100 * maximum(vscale(f) .* eps()))

    # Check that the points x are indeed extreme points of the function
    # operator.
    for k in 1:size(f.coeffs, 2)
        fx = evalop(fun_op, x[:, k])
        if maximum(abs.(fx[:, k] - y_exact[:, k])) > 10 * maximum(vscale(f) .* eps())
            pass6 = false
            break
        end
    end
    @test pass6

    # Test complex-array-valued TRIGTECH objects.
    f = make(TrigTech, x -> [exp(sin(2 * pi * x)), im * cos(20 * pi * x)])
    vals, pos = minandmax(f)
    f1 = make(TrigTech, x -> exp(sin(2 * pi * x)))
    vals1, pos1 = minandmax(f1)
    f2 = make(TrigTech, x -> im * cos(20 * pi * x))
    vals2, pos2 = minandmax(f2)
    @test ChebfunCore.mnorm(abs.(vals) - abs.([vals1 vals2]), Inf) < 1e2 * maximum(vscale(f) .* eps())
end
