# Port of tests/chebfun/test_waterfall.m.
using Chebfun, Test
include("../setup.jl")

@testset "chebfun/waterfall" begin
    doesNotCrash(fn) = try
        CairoMakie.plot(fn())
        true
    catch
        false
    end

    Q = chebfun(x -> [sin(pi * x), sin(pi * (x - 0.3)), sin(pi * (x - 0.6))])
    pass = falses(6)
    pass[1] = doesNotCrash(() -> waterfall(ChebAxes(), Q))
    pass[2] = doesNotCrash(() -> waterfall(ChebAxes(), chebfun(x -> 0 * x)))
    pass[3] = doesNotCrash(() -> waterfall(ChebAxes(), transpose(Q)))
    pass[4] = doesNotCrash(() -> waterfall(ChebAxes(), Q, [0, 0.3, 0.6]))
    pass[5] = doesNotCrash(() -> waterfall(ChebAxes(), Chebfun.cheb2quasi(Q)))
    pass[6] = doesNotCrash(() -> waterfall(ChebAxes(), Q, "LineWidth", 2, "FaceAlpha", 0.5, "FaceColor", "r"))
    @test all(pass)

    # The white surface and the edges:
    ax = waterfall(ChebAxes(), Q, [0, 0.3, 0.6])
    h1, h2 = ax.output[1]
    @test h1.FaceColor == [1.0, 1.0, 1.0] && h1.FaceAlpha == 0.75 && h1.EdgeColor == "none"
    @test size(h1.ZData) == (3, size(Chebfun.plotData(Q).yLine, 1))
    @test h1.YData[:, 1] == [0, 0.3, 0.6]
    @test size(h2.ZData) == (12, size(h1.ZData, 2))
    ax = waterfall(ChebAxes(), Q, "LineWidth", 2, "FaceAlpha", 0.5, "FaceColor", "r")
    h1, h2 = ax.output[1]
    @test h1.FaceAlpha == 0.5 && h1.FaceColor == [1.0, 0.0, 0.0] && h2.LineWidth == 2
end
