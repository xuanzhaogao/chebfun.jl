# Port of tests/chebtech/test_compose.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, vscale, chebpts, coeffs2vals, points, mnorm

@testset "chebtech/compose" begin
    pref = techPref(ChebTech2)
    for n in 1:4
        if n == 1
            testclass = ChebTech1
        else
            testclass = ChebTech2
            if n == 3
                pref.refinementFunction = "resampling"
            end
            if n == 4
                pref.extrapolate = true
            end
        end

        # Compose a scalar-valued CHEBTECH object with sin(x):
        f = make(testclass, x -> x)
        g = compose(f, sin, nothing, nothing, pref)
        h = make(testclass, sin)
        @test mnorm(h.coeffs - g.coeffs, Inf) < 10 * vscale(h)[1] * eps()

        # Compose an array-valued CHEBTECH object with sin(x):
        f = make(testclass, x -> [x, x])
        g = compose(f, sin, nothing, nothing, pref)
        h = make(testclass, x -> [sin(x), sin(x)])
        @test mnorm(h.coeffs - g.coeffs, Inf) < 10 * maximum(vscale(h) * eps())

        # Compose an array-valued CHEBTECH object with sin(x):
        f = make(testclass, x -> [x, x^2])
        g = compose(f, sin, nothing, nothing, pref)
        x = points(g)
        values = coeffs2vals(testclass, g.coeffs)
        @test mnorm(sin.([x x .^ 2]) - values, Inf) < 1e2 * maximum(vscale(h) * eps())

        # Compose an array-valued CHEBTECH object with sin(x):
        f = make(testclass, x -> [x, x, x^2])
        g = compose(f, sin, nothing, nothing, pref)
        x = points(g)
        values = coeffs2vals(testclass, g.coeffs)
        @test mnorm(sin.([x x x .^ 2]) - values, Inf) < 1e2 * maximum(vscale(h) * eps())

        # Compose 2 CHEBTECH objects with a binary function:
        f1 = make(testclass, x -> sin(x))
        f2 = make(testclass, x -> cos(x))
        g = compose(f1, +, f2, nothing, pref)
        x = points(g)
        h = make(testclass, sin.(x) + cos.(x))
        hvalues = coeffs2vals(testclass, h.coeffs)
        gvalues = coeffs2vals(testclass, g.coeffs)
        @test mnorm(hvalues - gvalues, Inf) < 10 * vscale(h)[1] * eps()

        # Compose 2 array-valued CHEBTECH objects with a binary function:
        f1 = make(testclass, x -> [sin(x), cos(x)])
        f2 = make(testclass, x -> [cos(x), exp(x)])
        g = compose(f1, *, f2, nothing, pref)
        h = make(testclass, x -> [sin(x) * cos(x), cos(x) * exp(x)])
        hvalues = coeffs2vals(testclass, h.coeffs)
        gvalues = coeffs2vals(testclass, g.coeffs)
        @test mnorm(hvalues - gvalues, Inf) < 10 * maximum(10 * vscale(h) * eps())

        # Compose g(f), when f and g are CHEBTECH objects:
        f = make(testclass, x -> x^2)
        g = make(testclass, x -> sin(x))
        h = compose(f, g)
        hvalues = coeffs2vals(testclass, h.coeffs)
        x = chebpts(testclass, length(h))
        @test mnorm(hvalues - sin.(x .^ 2), Inf) < 10 * vscale(h)[1] * eps()

        # Compose g(f), when f and g are CHEBTECH objects and g is array-valued:
        f = make(testclass, x -> x^2)
        g = make(testclass, x -> [sin(x), cos(x)])
        h = compose(f, g)
        x = chebpts(testclass, length(h))
        hvalues = coeffs2vals(testclass, h.coeffs)
        @test mnorm(hvalues - [sin.(x .^ 2) cos.(x .^ 2)], Inf) < 10 * maximum(vscale(h) * eps())

        # Compose g(f), when f and g are CHEBTECH objects and f is array-valued:
        f = make(testclass, x -> [x, x^2])
        g = make(testclass, x -> sin(x))
        h = compose(f, g)
        x = chebpts(testclass, length(h))
        hvalues = coeffs2vals(testclass, h.coeffs)
        @test mnorm(hvalues - [sin.(x) sin.(x .^ 2)], Inf) < 10 * maximum(vscale(h) * eps())

        # We cannot expect to compose two array-valued CHEBTECH objects f(g):
        id = try
            f = make(testclass, x -> [x, x^2])
            g = make(testclass, x -> [sin(x), cos(x)])
            compose(f, g)
            ""
        catch ME
            ME isa ChebfunError ? ME.identifier : string(ME)
        end
        @test id == "CHEBFUN:CHEBTECH:compose:arrval"

        # We can compose an array-valued and a scalar CHEBTECH with a binary op
        # (implicit expansion, MATLAB R2016b and above):
        ok = try
            f = make(testclass, x -> [x, x^2])
            g = make(testclass, x -> sin(x))
            compose(f, +, g)
            true
        catch
            false
        end
        @test ok
    end
end
