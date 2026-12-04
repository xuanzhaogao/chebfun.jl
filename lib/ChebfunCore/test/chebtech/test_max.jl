# Port of tests/chebtech/test_max.m
# (MATLAB `[y, x] = max(f)` is `findmax(f)`.)
using ChebfunCore, Test, LinearAlgebra, SpecialFunctions
using ChebfunCore: make, techPref, vscale

@testset "chebtech/max" begin
    pref = techPref(ChebTech2)

    # Spot-check the results for a given function.
    function test_spotcheck_max(testclass, fun_op, exact_max, pref)
        f = make(testclass, fun_op, nothing, pref)
        y, x = findmax(f)
        fx = fun_op.(x)
        return all(abs.(y .- exact_max) .< 10 * vscale(f) * eps()) &&
               all(abs.(fx .- exact_max) .< 10 * vscale(f) * eps())
    end

    for testclass in (ChebTech1, ChebTech2)
        # Spot-check the extrema for a few functions.
        @test test_spotcheck_max(testclass,
                                 x -> ((x - 0.2)^3 - (x - 0.2) + 1) * sec(x - 0.2),
                                 1.884217141925336, pref)
        @test test_spotcheck_max(testclass, x -> sin(10 * x), 1, pref)
        @test test_spotcheck_max(testclass, airyai, airyai(-1), pref)
        @test test_spotcheck_max(testclass, x -> -1 / (1 + x^2), -0.5, pref)
        @test test_spotcheck_max(testclass, x -> (x - 0.25)^3 * cosh(x),
                                 0.75^3 * cosh(1), pref)

        # Check operation for array-valued inputs.
        fun_op = x -> [sin(10 * x), airyai(x), (x - 0.25)^3 * cosh(x)]
        f = make(testclass, fun_op, nothing, pref)
        y, x = findmax(f)
        exact_max = [1 airyai(-1) 0.75^3 * cosh(1)]
        fx = [sin(10 * x[1]) airyai(x[2]) (x[3] - 0.25)^3 * cosh(x[3])]
        @test all(abs.(y - exact_max) .< 10 * eps()) && all(abs.(fx - exact_max) .< 10 * eps())

        # Test for complex-valued chebtech objects.
        @test test_spotcheck_max(testclass,
                                 x -> (x - 0.2) * (exp(im * (x - 0.2)) + im * sin(x - 0.2)),
                                 -0.434829305372008 + 2.236893806321343im, pref)
        z = x -> (x - 0.3 + im)^3 - 2im
        fun_op = x -> [sin(z(x)), sinh(z(x))]
        f = make(testclass, fun_op, nothing, pref)
        y, x = findmax(f)
        exact_max = [-10.017874927409903im 3.626860407847019]
        fx = [sin(z(x[1])) sinh(z(x[2]))]
        tol = 10 .* max.(vscale(f), eps())
        @test all(abs.(y - exact_max) .< tol) && all(abs.(fx - exact_max) .< tol)
    end
end
