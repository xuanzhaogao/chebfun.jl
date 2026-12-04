# Port of tests/chebtech/test_minandmax.m
using ChebfunCore, Test, LinearAlgebra, SpecialFunctions
using ChebfunCore: make, techPref, vscale, minandmax, mnorm

@testset "chebtech/minandmax" begin
    pref = techPref(ChebTech2)

    # Spot-check the results for a given function.
    function test_spotcheck_minmax(testclass, fun_op, exact_min, exact_max, pref)
        f = make(testclass, fun_op, nothing, pref)
        y, x = minandmax(f)
        y_exact = [exact_min; exact_max]
        fx = fun_op.(x)
        return (maximum(abs.(y - y_exact)) < 10 * vscale(f)[1] * eps()) &&
               (maximum(abs.(fx - y_exact)) < 10 * vscale(f)[1] * eps())
    end

    for testclass in (ChebTech1, ChebTech2)
        # Spot-check the extrema for a few functions.
        @test test_spotcheck_minmax(testclass,
                                    x -> ((x - 0.2)^3 - (x - 0.2) + 1) * sec(x - 0.2),
                                    0.710869767377087, 1.884217141925336, pref)
        @test test_spotcheck_minmax(testclass, x -> sin(10 * x), -1, 1, pref)
        @test test_spotcheck_minmax(testclass, airyai, airyai(1), airyai(-1), pref)
        @test test_spotcheck_minmax(testclass, x -> -1 / (1 + x^2), -1, -0.5, pref)
        @test test_spotcheck_minmax(testclass, x -> (x - 0.25)^3 * cosh(x),
                                    (-1.25)^3 * cosh(-1), 0.75^3 * cosh(1), pref)

        # Check operation for array-valued inputs.
        fun_op = x -> [sin(10 * x), airyai(x), (x - 0.25)^3 * cosh(x)]
        f = make(testclass, fun_op, nothing, pref)
        y, x = minandmax(f)
        y_exact = [-1 airyai(1) (-1.25)^3 * cosh(-1);
                   1 airyai(-1) 0.75^3 * cosh(1)]
        ok = all(abs.(vec(y) - vec(y_exact)) .< 10 * maximum(vscale(f) * eps()))
        # Check that the points x are indeed extreme points of the function
        # operator.
        for k in 1:size(f.coeffs, 2)
            fx = [fun_op(xi)[k] for xi in x[:, k]]
            if maximum(abs.(fx - y_exact[:, k])) > 1e1 * maximum(vscale(f) * eps())
                ok = false
                break
            end
        end
        @test ok

        # Test complex-array-valued CHEBTECH objects.
        f = make(testclass, x -> [exp(sin(2 * x)), im * cos(20 * x)])
        vals, pos = minandmax(f)
        f1 = make(testclass, x -> exp(sin(2 * x)))
        vals1, pos1 = minandmax(f1)
        f2 = make(testclass, x -> im * cos(20 * x))
        vals2, pos2 = minandmax(f2)
        @test mnorm(abs.(vals) - abs.([vals1 vals2]), Inf) < 1e2 * maximum(vscale(f) * eps())
        # Note, we don't expect pos(:,2) = pos2 as the min and max are not unique.
        @test mnorm(pos[:, 1] - vec(pos1), Inf) < 500 * maximum(vscale(f) * eps())
    end
end
