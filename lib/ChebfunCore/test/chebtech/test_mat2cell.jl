# Port of tests/chebtech/test_mat2cell.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, vscale, mat2cell

@testset "chebtech/mat2cell" begin
    pref = techPref(ChebTech2)
    for testclass in (ChebTech1, ChebTech2)
        f = make(testclass, x -> [sin(x), cos(x), exp(x)], nothing, pref)
        g = make(testclass, x -> sin(x), nothing, pref)
        h = make(testclass, x -> [cos(x), exp(x)], nothing, pref)

        F = mat2cell(f, 1, [1 2])
        @test sum(F[1] - g)[1] < 10 * vscale(g)[1] * eps()
        @test all(sum(F[2] - h) .< 10 * maximum(vscale(h) * eps()))
    end
end
