# Port of tests/chebtech/test_innerProduct.m
using ChebfunCore, Test, LinearAlgebra, SpecialFunctions
using ChebfunCore: make, techPref, vscale, innerProduct, mnorm

@testset "chebtech/innerProduct" begin
    pref = techPref(ChebTech2)
    # Fixed arbitrary numbers to use as multiplicative constants.
    alpha = -0.194758928283640 + 0.075474485412665im
    beta = -0.526634844879922 - 0.685484380523668im

    for testclass in (ChebTech1, ChebTech2)
        # Spot-check a few known results.
        f = make(testclass, x -> sin(2 * pi * x), nothing, pref)
        g = make(testclass, x -> cos(2 * pi * x), nothing, pref)
        tol_f = 10 * eps() * vscale(f)[1]
        tol_g = 10 * eps() * vscale(g)[1]
        @test abs(innerProduct(f, g)[1]) < max(tol_f, tol_g)

        g = make(testclass, x -> cos(4 * pi * x), nothing, pref)
        tol_g = 10 * eps() * vscale(g)[1]
        @test abs(innerProduct(f, g)[1]) < max(tol_f, tol_g)

        f = make(testclass, x -> exp(x), nothing, pref)
        g = make(testclass, x -> exp(-x), nothing, pref)
        tol_f = 10 * eps() * vscale(f)[1]
        tol_g = 10 * eps() * vscale(g)[1]
        @test abs(innerProduct(f, g)[1] - 2) < max(tol_f, tol_g)

        g = make(testclass, x -> sin(x), nothing, pref)
        tol_g = 10 * eps() * vscale(g)[1]
        exact = exp(1) * (sin(1) - cos(1)) / 2 - exp(-1) * (sin(-1) - cos(-1)) / 2
        @test abs(innerProduct(f, g)[1] - exact) < max(tol_f, tol_g)

        # Check a few known properties.
        f = make(testclass, x -> exp(x) - 1)
        g = make(testclass, x -> 1 / (1 + im * x^2))
        h = make(testclass, x -> sinh(x * exp(pi * im / 6)))
        tol_f = 10 * eps() * vscale(f)[1]
        tol_g = 10 * eps() * vscale(g)[1]
        tol_h = 10 * eps() * vscale(h)[1]

        ip1 = innerProduct(alpha * f, beta * g)
        ip2 = conj(alpha) * beta * innerProduct(f, g)
        @test abs(ip1[1] - ip2[1]) < max(tol_f, tol_g)

        ip1 = innerProduct(g, h)
        ip2 = innerProduct(h, g)
        @test abs(ip1[1] - conj(ip2[1])) < max(tol_g, tol_h)

        ip1 = innerProduct(f + g, h)
        ip2 = innerProduct(f, h) + innerProduct(g, h)
        @test abs(ip1[1] - ip2[1]) < maximum([tol_f tol_g tol_h])

        ip1 = innerProduct(f, g + h)
        ip2 = innerProduct(f, g) + innerProduct(f, h)
        @test abs(ip1[1] - ip2[1]) < maximum([tol_f, tol_g, tol_h])

        nf2 = innerProduct(f, f)
        ng2 = innerProduct(g, g)
        nh2 = innerProduct(h, h)
        n2vals = [nf2; ng2; nh2]
        @test isreal(n2vals) && all(real.(n2vals) .>= 0)

        # Check operation for array-valued chebtech objects.
        f = make(testclass, x -> [sin(x), cos(x)])
        g = make(testclass, x -> [exp(x), 1 / (1 + x^2), airyai(x)])
        tol_f = 10 * maximum(vscale(f) * eps())
        tol_g = 10 * maximum(vscale(g) * eps())
        ip = innerProduct(f, g)
        exact = [0.663493666631241 0 -0.135033172317858;
                 1.933421496200713 1.365866063614065 0.592109441404267]
        @test mnorm(vec(ip) - vec(exact), Inf) < max(tol_f, tol_g)

        # Check error conditions.
        # Can't take the inner product of a chebtech and a non-chebtech.
        id = try
            innerProduct(f, 2)
            ""
        catch ME
            ME isa ChebfunError ? ME.identifier : string(ME)
        end
        @test id == "CHEBFUN:CHEBTECH:innerProduct:input"
    end
end
