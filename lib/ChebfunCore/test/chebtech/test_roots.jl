# Port of tests/chebtech/test_roots.m
using ChebfunCore, Test, LinearAlgebra, SpecialFunctions
using ChebfunCore: make, techPref, feval, mnorm

@testset "chebtech/roots" begin
    pref = techPref(ChebTech2)
    for testclass in (ChebTech1, ChebTech2)
        # Test roots of a bessel function:
        map = x -> (x + 1) * 50
        f = make(testclass, x -> besselj(0, map(x)), nothing, pref)
        r = map.(roots(f))
        exact = [2.40482555769577276862163, 5.52007811028631064959660,
                 8.65372791291101221695437, 11.7915344390142816137431,
                 14.9309177084877859477626, 18.0710639679109225431479,
                 21.2116366298792589590784, 24.3524715307493027370579,
                 27.4934791320402547958773, 30.6346064684319751175496,
                 33.7758202135735686842385, 36.9170983536640439797695,
                 40.0584257646282392947993, 43.1997917131767303575241,
                 46.3411883716618140186858, 49.4826098973978171736028,
                 52.6240518411149960292513, 55.7655107550199793116835,
                 58.9069839260809421328344, 62.0484691902271698828525,
                 65.1899648002068604406360, 68.3314693298567982709923,
                 71.4729816035937328250631, 74.6145006437018378838205,
                 77.7560256303880550377394, 80.8975558711376278637723,
                 84.0390907769381901578795, 87.1806298436411536512617,
                 90.3221726372104800557177, 93.4637187819447741711905,
                 96.6052679509962687781216, 99.7468198586805964702799]
        @test length(r) == length(exact) && mnorm(r - exact, Inf) < 1e1 * length(f) * eps()

        # Test roots of an oscillatory function:
        k = 500
        f = make(testclass, x -> sin(pi * k * x), nothing, pref)
        r = roots(f)
        @test length(r) == 2k + 1 && mnorm(r - collect(-k:k) ./ k, Inf) < length(f) * eps()

        # Test a perturbed polynomial:
        f = make(testclass, x -> (x - 0.1) * (x + 0.9) * x * (x - 0.9) + 1e-14 * x^5, nothing, pref)
        r = roots(f)
        @test length(r) == 4 && mnorm(feval(f, r), Inf) < 1e2 * length(f) * eps()

        # Test a some simple polynomials:
        f = make(testclass, [-1; 1], nothing, pref)
        r = roots(f)
        @test all(r .== 0)

        f = make(testclass, [1; 0; 1])
        r = roots(f)
        @test length(r) == 2 && (mnorm(r, Inf) < eps())

        # Test some complex roots:
        f = make(testclass, x -> 1 + 25 * x^2, nothing, pref)
        r = roots(f, "complex", 1)
        @test length(r) == 2 && mnorm(r - [1im; -1im] / 5, Inf) < 10 * eps()

        f = make(testclass, x -> (1 + 25 * x^2) * exp(x), nothing, pref)
        r = roots(f, "complex", 1, "prune", 1)
        @test length(r) == 2 && mnorm(r - [1im; -1im] / 5, Inf) < 10 * length(f) * eps()

        f = make(testclass, x -> sin(100 * pi * x))
        r1 = roots(f, "complex", 1, "recurse", 0)
        r2 = roots(f, "complex", 1)
        @test length(r1) == 201 && length(r2) >= 213

        # Test an array-valued function:
        f = make(testclass, x -> [sin(pi * x), cos(pi * x)], nothing, pref)
        r = roots(f)
        r2 = [-1, 0, 1, -0.5, 0.5, NaN]
        @test all((vec(r) - r2 .< 10 * length(f) * eps()) .| isnan.(r2))

        # Adding test for 'qz' flag:
        f = make(testclass, x -> 1e-10 * x^3 + x^2 - 1e-12, nothing, pref)
        r = roots(f, "qz", 1)
        @test !isempty(r)
        @test mnorm(feval(f, r), Inf) < 10 * eps()

        # Add a rootfinding test for low degree non-even functions:
        f = make(testclass, x -> (x - 0.5) * (x - 1 / 3), nothing, pref)
        r = roots(f, "qz", 1)
        @test mnorm(feval(f, r), Inf) < eps()
    end
end
