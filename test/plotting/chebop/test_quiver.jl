# Port of tests/chebop/test_quiver.m
using Chebfun, Test, LinearAlgebra
include("../setup.jl")

@testset "chebop/quiver" begin
    # Test the chebop/quiver command.
    # chebop/quiver has to do with plotting, so we're mainly checking whether
    # nothing crashes, not the correctness of the results.

    # ChebAxes records the plot that MATLAB puts in an invisible figure.

    # A function to test whether an expression crashes or not.
    # Taken from tests/chebfun/test_plot.m (MATLAB subfunction doesNotCrash).
    doesNotCrash = fn -> try
        fn()
        true
    catch
        false
    end

    ## Nonlinear pendulum, second order, default options
    N = chebop(0, 10 * pi)
    N.op = (t, y) -> diff(y, 2) + sin(y)
    @test doesNotCrash(() -> quiver(ChebAxes(), N, [-2, 2, -1, 1]))

    ## Pass more options
    @test doesNotCrash(() -> quiver(ChebAxes(), N, [0, 1, 0, 2], "xpts", 25, "ypts", 25,
                                    "scale", 0.4, "normalize", true))
    ax = quiver(ChebAxes(), N, [0, 1, 0, 2], "xpts", 7, "ypts", 8, "scale", 0.4, "linewidth", 2)
    h = only(ax.output)
    @test size(h.XData) == (8, 7)
    @test h.LineWidth == 2
    @test h.AutoScale == "on" && h.AutoScaleFactor == 0.4
    @test get(ax, "XLim") == [0, 1] && get(ax, "YLim") == [0, 2]

    for scale in (0, -1)
        ax = quiver(ChebAxes(), N, "scale", scale)
        h = only(ax.output)
        @test h.AutoScale == "off" && h.AutoScaleFactor == 0.9
        _, _, _, u, v, _ = ChebfunMakieExt._quiver_scaled(h)
        @test u == vec(h.UData) && v == vec(h.VData)
    end

    ax = quiver(ChebAxes(), N, "ro")
    h = only(ax.output)
    @test h.Marker == "o" && h.LineStyle == "-" && h.ShowArrowHead == "off"
    shafts, markers = ChebfunMakieExt._makie_layers(h, ax)
    @test shafts.draw! === CairoMakie.lines!
    @test markers.attributes.marker == :circle
    @test markers.args == (vec(h.XData), vec(h.YData))
    @test only(quiver(ChebAxes(), N, "Marker", "o").output).ShowArrowHead == "on"

    ## Lotka-Volterra, first order coupled system
    N = chebop((t, u, v) -> [diff(u) - 2 .* u + u .* v; diff(v) + v - u .* v], [0, 4])
    @test doesNotCrash(() -> quiver(ChebAxes(), N, [0, 2, 0, 4], "normalize", true,
                                    "scale", 0.5, "linewidth", 2))

    ## Slopefield for a first order problem
    N = chebop((t, u) -> diff(u) - sin(t) .* u)
    @test doesNotCrash(() -> quiver(ChebAxes(), N, [-1.2 * pi, 1.2 * pi, -1, 1]))

    # ## Third order ODE should give an error
    # N = chebop(0, 10*pi);
    # N.op = @(t,y) diff(y, 3) + sin(y);
    # try
    #     quiver(N,[-2 2 -1 1]);
    # catch ME
    #     pass(5) = strcmp(ME.identifier, 'CHEBFUN:CHEBOP:quiver:tooHighOrder');
    # end
    #
    # ## Second order coupled system should also give an error
    # N = chebop(@(t,u,v) [diff(u,2)-2.*u+u.*v; diff(v)+v-u.*v], [0 4]);
    # try
    #     quiver(N,[-2 2 -1 1]);
    # catch ME
    #     pass(6) = strcmp(ME.identifier, 'CHEBFUN:CHEBOP:quiver:tooHighOrder');
    # end
end

@testset "chebop/spy" begin
    N = chebop((x, u, v) -> [diff(u) + v; diff(v)], [-1, 0, 1])
    ax = Chebfun.spy(ChebAxes(), N)
    @test [h.Type for h in ax.children] == ["patch", "patch", "line", "patch", "patch"]
    @test vec(ax.children[1].XData) == [0, -1, -1, 0]
    @test vec(ax.children[3].XData) == [3, 1]
    @test isempty(ax.props.XTick) && isempty(ax.props.YTick)
end
