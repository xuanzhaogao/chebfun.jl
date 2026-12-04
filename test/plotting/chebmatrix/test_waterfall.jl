# Port of tests/chebmatrix/test_waterfall.m (the WATERFALL data function of the
# plotting component).
using Chebfun, Test, LinearAlgebra
include("../setup.jl")

@testset "chebmatrix/waterfall" begin
    doesNotCrash(fn) = try
        fn()
        true
    catch
        false
    end
    Q = chebmatrix(Any[chebfun(x -> sin(pi * x)) chebfun(x -> sin(pi * (x - 0.3))) chebfun(x -> sin(pi * (x - 0.6)))])
    @test size(Q) == (1, 3)
    pass = falses(3)
    pass[1] = doesNotCrash(() -> waterfall(ChebAxes(), Q))
    pass[2] = doesNotCrash(() -> waterfall(ChebAxes(), Q, [0, 0.3, 0.6]))
    pass[3] = doesNotCrash(() -> waterfall(ChebAxes(), Q, "LineWidth", 2, "FaceAlpha", 0.5, "FaceColor", "r"))
    @test all(pass)

    # (Extra check.)  One waterfall (white surface and edges) per row:
    ax = waterfall(ChebAxes(), Q, [0, 0.3, 0.6])
    @test length(ax.output[1]) == 1 && length(ax.output[1][1]) == 2
    @test ax.children[1].YData[:, 1] == [0, 0.3, 0.6]
end
