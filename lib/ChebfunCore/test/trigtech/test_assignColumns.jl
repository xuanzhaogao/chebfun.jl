# Port of tests/trigtech/test_assignColumns.m
using ChebfunCore, Test, LinearAlgebra, Random
using ChebfunCore: make, techPref, vscale, assignColumns, evalop

@testset "trigtech/assignColumns" begin
    pref = techPref(TrigTech)

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    f = make(TrigTech, x -> [sin(pi * x), cos(pi * x), exp(im * pi * x)], nothing, pref)

    g = make(TrigTech, x -> [exp(cos(pi * x)), exp(sin(pi * x))], nothing, pref)
    h = assignColumns(f, [1, 3], g)
    h_exact = x -> [exp(cos(pi * x)), cos(pi * x), exp(sin(pi * x))]
    err = feval(h, x) - evalop(h_exact, x)
    @test h.ishappy && (norm(vec(err), Inf) < 3e2 * maximum(vscale(h)) * eps())

    g = make(TrigTech, x -> x, nothing, pref)
    h = assignColumns(f, 1, g)
    @test !h.ishappy

    h = assignColumns(f, 1, [])
    h_exact = x -> [cos(pi * x), exp(im * pi * x)]
    err = feval(h, x) - evalop(h_exact, x)
    @test size(vscale(h)) == (1, 2) && (norm(vec(err), Inf) < 3e2 * maximum(vscale(h)) * eps())

    f = make(TrigTech, x -> sin(pi * x))
    g = make(TrigTech, x -> cos(pi * x))
    h = assignColumns(f, 1, g)
    @test isequal(h, g)
end
