# Port of tests/chebtech/test_min.m
# (MATLAB `[y, x] = min(f)` is `findmin(f)`.)
using ChebfunCore, Test, LinearAlgebra, SpecialFunctions
using ChebfunCore: make, techPref, vscale

@testset "chebtech/min" begin
    pref = techPref(ChebTech2)

    # Spot-check the results for a given function.
    function test_spotcheck_min(testclass, fun_op, exact_min, pref)
        f = make(testclass, fun_op, nothing, pref)
        y, x = findmin(f)
        fx = fun_op.(x)
        return (abs(y[1] - exact_min) < 1e2 * vscale(f)[1] * eps()) &&
               (abs(fx[1] - exact_min) < 1e2 * vscale(f)[1] * eps())
    end

    for testclass in (ChebTech1, ChebTech2)
        # Spot-check the extrema for a few functions.
        @test test_spotcheck_min(testclass,
                                 x -> -((x - 0.2)^3 - (x - 0.2) + 1) * sec(x - 0.2),
                                 -1.884217141925336, pref)
        @test test_spotcheck_min(testclass, x -> -sin(10 * x), -1, pref)
        @test test_spotcheck_min(testclass, x -> -airyai(x), -airyai(-1), pref)
        @test test_spotcheck_min(testclass, x -> 1 / (1 + x^2), 0.5, pref)
        @test test_spotcheck_min(testclass, x -> -(x - 0.25)^3 * cosh(x),
                                 -0.75^3 * cosh(1), pref)

        # Check operation for array-valued inputs.
        fun_op = x -> -[sin(10 * x), airyai(x), (x - 0.25)^3 * cosh(x)]
        f = make(testclass, fun_op, nothing, pref)
        y, x = findmin(f)
        exact_max = -[1 airyai(-1) 0.75^3 * cosh(1)]
        fx = -[sin(10 * x[1]) airyai(x[2]) (x[3] - 0.25)^3 * cosh(x[3])]
        tol = 10 * maximum(vscale(f) * eps())
        @test all(abs.(y - exact_max) .< tol) && all(abs.(fx - exact_max) .< tol)

        # Test for complex-valued chebtech objects.
        @test test_spotcheck_min(testclass, x -> exp(im * x) - 0.5im * sin(x) + x,
                                 0.074968381369117 - 0.319744137826069im, pref)
        fun_op = x -> [exp(im * x) - 0.5im * sin(x) + x, (1 + 0.5 * (x - 0.1)^2) * exp(im * x)]
        f = make(testclass, fun_op, nothing, pref)
        y, x = findmin(f)
        exact_max = [0.074968381369117 - 0.319744137826069im 0.995004165278026 + 0.099833416646827im]
        fx = [fun_op(x[1])[1] fun_op(x[2])[2]]
        tol = 1e2 * maximum(vscale(f) * eps())
        @test all(abs.(y - exact_max) .< tol) && all(abs.(fx - exact_max) .< tol)
    end
end
