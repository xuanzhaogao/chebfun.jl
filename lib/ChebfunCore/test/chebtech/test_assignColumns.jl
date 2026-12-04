# Port of tests/chebtech/test_assignColumns.m
using ChebfunCore, Test, LinearAlgebra, Random
using ChebfunCore: make, techPref, vscale, assignColumns, feval, msqrt, mnorm

@testset "chebtech/assignColumns" begin
    pref = techPref(ChebTech2)
    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    for testclass in (ChebTech1, ChebTech2)
        f = make(testclass, x -> [sin(x), cos(x), exp(x)], nothing, pref)

        g = make(testclass, x -> [x, x^2], nothing, pref)
        h = assignColumns(f, [1, 3], g)
        h_exact = x -> [x cos.(x) x .^ 2]
        err = feval(h, x) - h_exact(x)
        @test h.ishappy && mnorm(vec(err), Inf) < 10 * maximum(vscale(h) * eps())

        g = make(testclass, x -> msqrt(x), nothing, pref)
        h = assignColumns(f, 1, g)
        @test !h.ishappy

        h = assignColumns(f, 1, nothing)
        @test size(vscale(h)) == (1, 2)
    end
end
