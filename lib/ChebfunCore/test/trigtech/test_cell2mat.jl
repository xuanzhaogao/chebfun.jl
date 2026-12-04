# Port of tests/trigtech/test_cell2mat.m
using ChebfunCore, Test
using ChebfunCore: make, techPref, vscale, cell2mat

@testset "trigtech/cell2mat" begin
    pref = techPref(TrigTech)

    f = make(TrigTech, x -> [sin(pi * x), cos(pi * x), exp(2 * im * pi * x)], nothing, pref)
    g = make(TrigTech, x -> sin(pi * x), nothing, pref)
    h = make(TrigTech, x -> [cos(pi * x), exp(2 * im * pi * x)], nothing, pref)

    # ([g h] concatenates the columns, as MATLAB's horzcat.)
    F = cell2mat([g h])
    # (MATLAB's < compares the real parts of complex numbers.)
    @test all(real.(sum(F - f)) .< maximum(vscale(f) .* eps()))
end
