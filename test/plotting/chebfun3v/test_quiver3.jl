# Port of tests/chebfun3v/test_quiver3.m
using Chebfun, Test, LinearAlgebra
include("../setup.jl")

@testset "chebfun3v/quiver3" begin
    # Check that quiver3 draws the field and leaves hold off.
    dom = [-2, 2, -3, 3, -4, 4]
    F = chebfun3v((x, y, z) -> x, (x, y, z) -> y, (x, y, z) -> z, dom)
    pass = try
        xx, yy, zz, v1, v2, v3 = quiver3Data(F)
        size(xx) == (7, 7, 7) && size(v1) == (7, 7, 7)
    catch
        false
    end
    @test pass
    ax = ChebAxes()
    hold(ax, false)
    @test quiver3(ax, F) === ax && !ishold(ax)
    @test quiver3(F).axis isa CairoMakie.Axis3

    ax = quiver3(ChebAxes(), F, 0, "r--o", "LineWidth", 2)
    q = only(ax.output)
    @test q.AutoScale == "off"
    @test q.Color == [1, 0, 0] && q.LineStyle == "--" && q.Marker == "o"
    @test q.ShowArrowHead == "off" && q.LineWidth == 2
    @test [get(ax, "XLim"); get(ax, "YLim"); get(ax, "ZLim")] == dom
    @test ax.props.XLimMode == ax.props.YLimMode == ax.props.ZLimMode == "manual"
    result = quiver3(F, 0, "r--o", "LineWidth", 2)
    @test result.axis.limits[] == ((-2.0, 2.0), (-3.0, 3.0), (-4.0, 4.0))
    shafts = only(filter(p -> p isa CairoMakie.Lines, rendered_plots(result)))
    markers = only(filter(p -> p isa CairoMakie.Scatter, rendered_plots(result)))
    @test shafts.color[] == CairoMakie.RGBAf(1, 0, 0, 1)
    @test shafts.linestyle[] == CairoMakie.Makie.to_linestyle(:dash)
    # The tip uses the sampled vector without rescaling.
    tip = CairoMakie.Makie.Point3d(q.XData[1] + q.UData[1], q.YData[1] + q.VData[1],
                                  q.ZData[1] + q.WData[1])
    @test shafts[1][][2] == tip
    @test markers.marker[] == CairoMakie.Makie.to_spritemarker(:circle)
    q = only(quiver3(ChebAxes(), F, 2).output)
    @test q.AutoScale == "on" && q.AutoScaleFactor == 2
    # MATLAB R2025a ScaleFactor for this grid.
    @test ChebfunMakieExt._quiver_scaled(q)[4][1] ≈ 0.32547330581363226 * q.UData[1]
    @test only(quiver3(ChebAxes(), F, "off").output).AutoScale == "off"

    empty_field = chebfun3v()
    ax = quiver3(ChebAxes(), empty_field)
    @test only(ax.output).Type == "quiver" && isempty(only(ax.output).XData)
    @test quiver3(empty_field).axis isa CairoMakie.Axis3
    result = CairoMakie.arrows3d(empty_field)
    @test result.plot isa CairoMakie.Arrows3D
    @test isempty(result.plot[1][]) && isempty(result.plot[2][])
end
