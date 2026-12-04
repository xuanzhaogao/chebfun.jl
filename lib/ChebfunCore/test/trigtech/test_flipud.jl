# Port of tests/trigtech/test_flipud.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, vscale, flipud, mnorm

@testset "trigtech/flipud" begin
    pref = techPref(TrigTech)

    # Conduct a few very straightforward tests.
    f = make(TrigTech, x -> sin(pi * x), nothing, pref)
    g = make(TrigTech, x -> -sin(pi * x), nothing, pref)
    h = flipud(f)
    @test norm(g.coeffs - h.coeffs, Inf) < 10 * vscale(h)[1] * eps()

    f = make(TrigTech, x -> [sin(sin(pi * x)), exp(im * pi * x)], nothing, pref)
    g = make(TrigTech, x -> [-sin(sin(pi * x)), exp(-im * pi * x)], nothing, pref)
    h = flipud(f)
    @test mnorm(g.coeffs - h.coeffs, Inf) < 100 * maximum(vscale(h) .* eps())

    # Test even length trigtechs
    f = make(TrigTech, x -> [cos(pi * x), exp(8im * pi * x) - exp(7im * pi * x)], nothing, pref)
    m = 2 * ceil(Int, size(f, 1) / 2)
    f = prolong(f, m)
    g = make(TrigTech, x -> [cos(pi * x), exp(-8im * pi * x) - exp(-7im * pi * x)], nothing, pref)
    g = prolong(g, m)
    h = flipud(f)
    @test mnorm(g.coeffs - h.coeffs, Inf) < 100 * maximum(vscale(h) .* eps())
end
