# Port of tests/bndfun/test_innerProduct.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using ChebfunCore: MStruct, feval, innerProduct, mpower
using Base: get

@testset "bndfun/innerProduct" begin
    pref = chebfunpref()
    vsm = f -> maximum(get(f, :vscale))
    s = x -> x isa AbstractArray ? x[1] : x      # 1x1 result -> scalar

    # Set a tolerance.  (pref.chebfuneps doesn't matter here.)
    tol = 10 * eps()

    # Set a domain
    dom = [-2.0, 7.0]

    # Fixed arbitrary numbers to use as multiplicative constants.
    alpha = -0.194758928283640 + 0.075474485412665im
    beta = -0.526634844879922 - 0.685484380523668im

    # Spot-check a few known results.

    f = bndfun(x -> sin(2 * pi * x), MStruct(domain = dom), pref)
    g = bndfun(x -> cos(2 * pi * x), MStruct(domain = dom), pref)
    @test abs(s(innerProduct(f, g))) < 10 * eps()

    g = bndfun(x -> cos(4 * pi * x), MStruct(domain = dom), pref)
    @test abs(s(innerProduct(f, g))) < 10 * eps()

    f = bndfun(x -> exp(x), MStruct(domain = dom), pref)
    g = bndfun(x -> exp(-x), MStruct(domain = dom), pref)
    @test abs(s(innerProduct(f, g)) - 9) < 1e2 * max(vsm(f), vsm(g)) * eps()

    g = bndfun(x -> sin(x), MStruct(domain = dom), pref)
    exact = exp(7) * (sin(7) - cos(7)) / 2 - exp(-2) * (sin(-2) - cos(-2)) / 2
    @test abs(s(innerProduct(f, g)) - exact) < max(vsm(f), vsm(g)) * 10 * eps()

    # Check a few known properties.

    f = bndfun(x -> exp(im * x) - 1, MStruct(domain = dom), pref)
    g = bndfun(x -> 1 / (1 + im * x^2), MStruct(domain = dom), pref)
    h = bndfun(x -> sinh(x * exp(pi * im / 6)), MStruct(domain = dom), pref)

    ip1 = s(innerProduct(alpha * f, beta * g))
    ip2 = conj(alpha) * beta * s(innerProduct(f, g))
    @test abs(ip1 - ip2) < 10 * tol

    ip1 = s(innerProduct(g, h))
    ip2 = s(innerProduct(h, g))
    @test abs(ip1 - conj(ip2)) < tol

    ip1 = s(innerProduct(f + g, h))
    ip2 = s(innerProduct(f, h)) + s(innerProduct(g, h))
    @test abs(ip1 - ip2) < max(vsm(f) + vsm(g), vsm(h)) * tol

    ip1 = s(innerProduct(f, g + h))
    ip2 = s(innerProduct(f, g)) + s(innerProduct(f, h))
    @test abs(ip1 - ip2) < max(vsm(g) + vsm(h), vsm(f)) * tol

    nf2 = s(innerProduct(f, f))
    ng2 = s(innerProduct(g, g))
    nh2 = s(innerProduct(h, h))
    n2vals = [nf2; ng2; nh2]
    @test isreal(n2vals) && all(real(n2vals) .>= 0)

    # Check operation for array-valued bndfun objects.

    f = bndfun(x -> [sin(x), cos(x)], MStruct(domain = dom), pref)
    g = bndfun(x -> [exp(x), 1 / (1 + x^2), airyai(x)], MStruct(domain = dom), pref)
    ip = innerProduct(f, g)
    exact = [-53.1070904269318222 0.0025548835039100 -0.4683303433821355
             773.70343924989359096771 1.3148120368924471 0.6450791915572742]
    @test norm(vec(ip) - vec(exact), Inf) < 10 * max(eps(), eps()) * max(vsm(f), vsm(g))

    # Check error conditition
    # Can't take the inner product of a bndfun and a non-bndfun.
    id = try
        innerProduct(f, 2)
        ""
    catch ME
        ME isa ChebfunError ? ME.identifier : ""
    end
    @test id == "CHEBFUN:BNDFUN:innerProduct:input"

    # Test on singular function:

    pow1 = -0.3
    pow2 = -0.5
    op1 = x -> mpower(x - dom[2], pow1) * sin(x)
    op2 = x -> mpower(x - dom[2], pow2) * cos(3 * x)
    pref.blowup = true
    data = MStruct()
    data.domain = dom
    data.exponents = [0, pow1]
    f = bndfun(op1, data, pref)
    data.domain = dom
    data.exponents = [0, pow2]
    g = bndfun(op2, data, pref)
    I = s(innerProduct(f, g))
    I_exact = -0.65182492763883119 + 0.47357853074362785im
    err = abs(I - I_exact)
    tol = 5e2 * eps() * abs(I_exact)
    @test err < tol
end
