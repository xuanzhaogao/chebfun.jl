# Port of tests/trigtech/test_prolong.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, vscale, coeffs2vals, mnorm

@testset "trigtech/prolong" begin
    pref = techPref(TrigTech)

    F = x -> exp(sin(pi * x))
    f = make(TrigTech, F, nothing, pref)

    # Odd prolongation.
    k = 101
    go = prolong(f, k)
    x = trigpts(TrigTech, k)
    @test size(go, 1) == k && norm(vec(go.values) - F.(x), Inf) < 10 * vscale(go)[1] * eps()

    # Even prolongation.
    k = 100
    ge = prolong(f, k)
    x = trigpts(TrigTech, k)
    @test size(ge, 1) == k && norm(vec(ge.values) - F.(x), Inf) < 10 * vscale(ge)[1] * eps()

    # Odd restriction from odd length f.
    k = 89
    g = prolong(go, k)
    x = trigpts(TrigTech, k)
    @test size(g, 1) == k && norm(vec(g.values) - F.(x), Inf) < 10 * vscale(g)[1] * eps()

    # Even restriction from odd length f.
    k = 88
    g = prolong(go, k)
    x = trigpts(TrigTech, k)
    @test size(g, 1) == k && norm(vec(g.values) - F.(x), Inf) < 10 * vscale(g)[1] * eps()

    # Odd restriction from even length f.
    k = 89
    g = prolong(ge, k)
    x = trigpts(TrigTech, k)
    @test size(g, 1) == k && norm(vec(g.values) - F.(x), Inf) < 10 * vscale(g)[1] * eps()

    # Even restriction from even length f.
    k = 88
    g = prolong(ge, k)
    x = trigpts(TrigTech, k)
    @test size(g, 1) == k && norm(vec(g.values) - F.(x), Inf) < 10 * vscale(g)[1] * eps()

    # Restriction to length 1.
    g = prolong(f, 1)
    @test size(g, 1) == 1

    # Array-valued tests.
    F = x -> exp(sin(pi * x))
    f = make(TrigTech, x -> [F(x), -F(x)], nothing, pref)
    k = 101
    g = prolong(f, k)
    x = trigpts(TrigTech, k)
    values = coeffs2vals(TrigTech, g.coeffs)
    @test size(g, 1) == k && mnorm(values - [F.(x) -F.(x)], Inf) < 100 * maximum(vscale(g) .* eps())

    g = prolong(f, 1)
    @test size(g, 1) == 1

    # Same length test
    g = prolong(f, size(f, 1))
    fvalues = coeffs2vals(TrigTech, f.coeffs)
    gvalues = coeffs2vals(TrigTech, g.coeffs)
    @test all(vec(fvalues) .== vec(gvalues))

    # Values test.
    v = [1 2 3]
    f = make(TrigTech, v, nothing, pref)
    g = prolong(f, 5)
    values = coeffs2vals(TrigTech, g.coeffs)
    @test mnorm(values - repeat([1 2 3], 5, 1), Inf) < 10 * maximum(vscale(g) .* eps())
end
