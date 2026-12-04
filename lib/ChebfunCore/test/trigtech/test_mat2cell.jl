# Port of tests/trigtech/test_mat2cell.m
using ChebfunCore, Test
using ChebfunCore: make, techPref, vscale, mat2cell

@testset "trigtech/mat2cell" begin
    pref = techPref(TrigTech)

    f = make(TrigTech, x -> [sin(pi * x), cos(pi * x), exp(cos(pi * x))], nothing, pref)
    g = make(TrigTech, x -> sin(pi * x), nothing, pref)
    h = make(TrigTech, x -> [cos(pi * x), exp(cos(pi * x))], nothing, pref)

    F = mat2cell(f, 1, [1 2])
    @test sum(F[1] - g)[1] < 10 * vscale(g)[1] * eps()
    @test all(sum(F[2] - h) .< 10 * maximum(vscale(h) .* eps()))
end
