# Port of tests/trigtech/test_compose.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, vscale, coeffs2vals, points, mnorm

@testset "trigtech/compose" begin
    pref = techPref(TrigTech)
    errid = f -> try
        f(); ""
    catch e
        e isa ChebfunError ? e.identifier : sprint(showerror, e)
    end

    # Compose a scalar-valued TRIGTECH object with sin(x):
    f = make(TrigTech, x -> pi * cos(pi * (x - 0.1)))
    g = compose(f, sin, nothing, nothing, pref)
    h = make(TrigTech, x -> sin(pi * cos(pi * (x - 0.1))))
    n = max(length(g), length(h))
    g = prolong(g, n); h = prolong(h, n)
    @test norm(h.coeffs - g.coeffs, Inf) < 10 * vscale(h)[1] * eps()

    # Compose an array-valued TRIGTECH object with sin(x):
    f = make(TrigTech, x -> [pi * cos(pi * x), pi * cos(2 * pi * x)])
    g = compose(f, sin, nothing, nothing, pref)
    h = make(TrigTech, x -> [sin(pi * cos(pi * x)), sin(pi * cos(2 * pi * x))])
    n = max(length(g), length(h))
    g = prolong(g, n); h = prolong(h, n)
    @test mnorm(h.coeffs - g.coeffs, Inf) < 10 * maximum(vscale(h) .* eps())

    # Compose an array-valued TRIGTECH object with sin(x):
    f = make(TrigTech, x -> [pi * cos(pi * x), pi * cos(2 * pi * x)])
    g = compose(f, sin, nothing, nothing, pref)
    x = points(g)
    values = g.values
    @test mnorm(sin.([pi * cos.(pi * x) pi * cos.(2 * pi * x)]) - values, Inf) <
          100 * maximum(vscale(h) .* eps())

    # Compose an array-valued TRIGTECH object with sin(x):
    f = make(TrigTech, x -> [pi * cos(pi * x), pi * cos(2 * pi * x), pi * cos(3 * pi * x)])
    g = compose(f, sin, nothing, nothing, pref)
    x = points(g)
    values = g.values
    @test mnorm(sin.([pi * cos.(pi * x) pi * cos.(2 * pi * x) pi * cos.(3 * pi * x)]) - values, Inf) <
          100 * maximum(vscale(h) .* eps())

    # Compose 2 TRIGTECH objects with a binary function:
    f1 = make(TrigTech, x -> exp(sin(pi * x)))
    f2 = make(TrigTech, x -> exp(cos(pi * x)))
    g = compose(f1, +, f2, nothing, pref)
    x = points(g)
    h = make(TrigTech, exp.(sin.(pi * x)) + exp.(cos.(pi * x)))
    hvalues = coeffs2vals(TrigTech, h.coeffs)
    gvalues = coeffs2vals(TrigTech, g.coeffs)
    @test norm(hvalues - gvalues, Inf) < 10 * vscale(h)[1] * eps()

    # Compose 2 array-valued TRIGTECH objects with a binary function:
    f1 = make(TrigTech, x -> exp.([sin(pi * x), cos(pi * x)]))
    f2 = make(TrigTech, x -> exp.([cos(pi * x), sin(pi * cos(pi * x))]))
    g = compose(f1, *, f2, nothing, pref)
    x = points(g)
    h = make(TrigTech, [exp.(sin.(pi * x) + cos.(pi * x)) exp.(cos.(pi * x) + sin.(pi * cos.(pi * x)))])
    hvalues = coeffs2vals(TrigTech, h.coeffs)
    gvalues = coeffs2vals(TrigTech, g.coeffs)
    @test mnorm(hvalues - gvalues, Inf) < maximum(1e2 * vscale(h) .* eps())

    # Compose g(f), when f and g are TRIGTECH objects:
    f = make(TrigTech, x -> sin(pi * x))
    g = make(TrigTech, x -> exp(cos(pi * x)))
    h = compose(f, g)
    hvalues = coeffs2vals(TrigTech, h.coeffs)
    x = trigpts(TrigTech, length(h))
    @test norm(hvalues - exp.(cos.(pi * sin.(pi * x))), Inf) < 10 * vscale(h)[1] * eps()

    # Compose g(f), when f and g are TRIGTECH objects and g is array-valued:
    f = make(TrigTech, x -> cos(pi * sin(pi * x)))
    g = make(TrigTech, x -> [sin(pi * (x - 0.1)), cos(pi * (x + 0.5))])
    h = compose(f, g)
    x = trigpts(TrigTech, length(h))
    hvalues = coeffs2vals(TrigTech, h.coeffs)
    @test mnorm(hvalues - [sin.(pi * (cos.(pi * sin.(pi * x)) .- 0.1)) cos.(pi * (cos.(pi * sin.(pi * x)) .+ 0.5))], Inf) <
          100 * maximum(vscale(h) .* eps())

    # Compose g(f), when f and g are TRIGTECH objects and f is array-valued:
    f = make(TrigTech, x -> [sin(pi * (x - 0.1)), cos(pi * (x + 0.5))])
    g = make(TrigTech, x -> cos(pi * sin(pi * x)))
    h = compose(f, g)
    x = trigpts(TrigTech, length(h))
    hvalues = coeffs2vals(TrigTech, h.coeffs)
    @test mnorm(hvalues - cos.(pi * sin.(pi * [sin.(pi * (x .- 0.1)) cos.(pi * (x .+ 0.5))])), Inf) <
          100 * maximum(vscale(h) .* eps())

    # We cannot expect to compose two array-valued TRIGTECH objects f(g):
    f = make(TrigTech, x -> [exp(pi * cos(pi * (x - 0.14))), exp(pi * sin(pi * (x - 0.14)))])
    g = make(TrigTech, x -> [sin(pi * x), cos(pi * x)])
    @test errid(() -> compose(f, g)) == "CHEBFUN:TRIGTECH:compose:arrval"

    # We cannot expect to compose two array-valued TRIGTECH objects in this way:
    f = make(TrigTech, x -> [cos(pi * x), sin(pi * (x - 0.17))])
    g = make(TrigTech, x -> sin(pi * x))
    @test errid(() -> compose(f, +, g)) == "CHEBFUN:TRIGTECH:compose:dim"
end
