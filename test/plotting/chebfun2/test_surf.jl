using Chebfun, Test, LinearAlgebra, Random
include("../setup.jl")
using Chebfun: linspace, _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_surf.m.
@testset "chebfun2/surf" begin
    f = chebfun2((x, y) -> cos(x * y))
    x = chebfun2((x, y) -> x)
    y = chebfun2((x, y) -> y)
    pass = true
    try
        surfData(f)
        surfData(f, f)
        surfData(f, f, f)
        surfData(f, "numpts", 10)
        surfData(x, y, f)
        surfData(x, y, f, "edgecolor", "r")
    catch ME
        pass = false
    end
    @test pass
    for args in ((f,), (f, f), (f, f, f), (f, "numpts", 10),
                 (x, y, f), (x, y, f, "edgecolor", "r"))
        @test surf(args...) isa CairoMakie.Makie.FigureAxisPlot
    end
end
