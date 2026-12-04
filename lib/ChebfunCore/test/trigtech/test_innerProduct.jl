# Port of tests/trigtech/test_innerProduct.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, vscale

@testset "trigtech/innerProduct" begin
    pref = techPref(TrigTech)
    errid = f -> try
        f(); ""
    catch e
        e isa ChebfunError ? e.identifier : sprint(showerror, e)
    end

    # Fixed arbitrary numbers to use as multiplicative constants.
    alpha = -0.194758928283640 + 0.075474485412665im
    beta = -0.526634844879922 - 0.685484380523668im

    # Spot-check a few known results.

    # Orthogonality test
    f = make(TrigTech, x -> sin(2 * pi * x), nothing, pref)
    g = make(TrigTech, x -> cos(2 * pi * x), nothing, pref)
    tol_f = 10 * eps() * vscale(f)[1]
    tol_g = 10 * eps() * vscale(g)[1]
    @test abs(innerProduct(f, g)[1]) < max(tol_f, tol_g)

    # Orthogonality test
    g = make(TrigTech, x -> cos(4 * pi * x), nothing, pref)
    tol_g = 10 * eps() * vscale(g)[1]
    @test abs(innerProduct(f, g)[1]) < max(tol_f, tol_g)

    # Easy known result
    f = make(TrigTech, x -> exp(cos(pi * x)), nothing, pref)
    g = make(TrigTech, x -> exp(-cos(pi * x)), nothing, pref)
    tol_f = 10 * eps() * vscale(f)[1]
    tol_g = 10 * eps() * vscale(g)[1]
    @test abs(innerProduct(f, g)[1] - 2) < max(tol_f, tol_g)

    # Harder known result
    f = make(TrigTech, x -> 1 + 0 * x, nothing, pref)
    g = make(TrigTech, x -> sin(pi * x)^4, nothing, pref)
    tol_g = 10 * eps() * vscale(g)[1]
    exact = 3 / 4
    @test abs(innerProduct(f, g)[1] - exact) < max(tol_f, tol_g)

    # Check a few known properties.
    f = make(TrigTech, x -> sin(pi * x)^4)
    g = make(TrigTech, x -> exp(cos(2 * pi * x)))
    h = make(TrigTech, x -> exp(im * 4 * pi * x))
    tol_f = 10 * eps() * vscale(f)[1]
    tol_g = 10 * eps() * vscale(g)[1]
    tol_h = 10 * eps() * vscale(h)[1]

    ip1 = innerProduct(alpha * f, beta * g)[1]
    ip2 = conj(alpha) * beta * innerProduct(f, g)[1]
    @test abs(ip1 - ip2) < max(tol_f, tol_g)

    ip1 = innerProduct(g, h)[1]
    ip2 = innerProduct(h, g)[1]
    @test abs(ip1 - conj(ip2)) < max(tol_g, tol_h)

    ip1 = innerProduct(f + g, h)[1]
    ip2 = innerProduct(f, h)[1] + innerProduct(g, h)[1]
    @test abs(ip1 - ip2) < maximum([tol_f, tol_g, tol_h])

    ip1 = innerProduct(f, g + h)[1]
    ip2 = innerProduct(f, g)[1] + innerProduct(f, h)[1]
    @test abs(ip1 - ip2) < maximum([tol_f, tol_g, tol_h])

    nf2 = innerProduct(f, f)[1]
    ng2 = innerProduct(g, g)[1]
    nh2 = innerProduct(h, h)[1]
    n2vals = [nf2; ng2; nh2]
    @test isreal(n2vals) && all(real.(n2vals) .>= 0)

    # Check operation for array-valued trigtech objects.
    f = make(TrigTech, x -> [cos(pi * sin(2 * pi * x)), exp(sin(2 * pi * x)), sin(pi * sin(pi * x))])
    g = make(TrigTech, x -> [exp(cos(pi * x)), exp(-sin(2 * pi * x)), cos(pi * x)])
    tol_f = 10 * maximum(vscale(f) .* eps())
    tol_g = 10 * maximum(vscale(g) .* eps())
    ip = innerProduct(f, g)
    exact = [-0.765066454912991 -1.032310819204998 0
             3.204359383938947 2 0
             0 0 0]
    @test norm(vec(ip) - vec(exact), Inf) < max(tol_f, tol_g)

    # Check error conditions.

    # Can't take the inner product of a trigtech and a non-chebtech.
    @test errid(() -> innerProduct(f, 2)) == "CHEBFUN:TRIGTECH:innerProduct:input"
end
