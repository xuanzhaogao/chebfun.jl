using Chebfun, Test
include("../setup.jl")

@testset "ballfunv quiver" begin
    v = ballfunv((x, y, z) -> x, (x, y, z) -> y, (x, y, z) -> z)
    ax = Chebfun.quiver(v, "numpts", 5)
    q = only(ax.children)
    @test q.AutoScaleFactor == 2.5
    @test q.UData ≈ q.XData
    @test q.VData ≈ q.YData
    @test q.WData ≈ q.ZData
    @test q.Magnitude ≈ sqrt.(q.UData .^ 2 + q.VData .^ 2 + q.WData .^ 2)
    @test ax.props.CLim ≈ [0, 1]

    x, y, z, u, vscaled, w = ChebfunPlotsExt._quiver_scaled(q)
    d, f, (xs, ys, zs) = only(ChebfunPlotsExt._ballfun_quiver_series(q, ax))
    @test f[:seriestype] == :path3d
    @test length(xs) == 7length(x)
    @test (xs[1:7:end], ys[1:7:end], zs[1:7:end]) == (x, y, z)
    @test (xs[2:7:end], ys[2:7:end], zs[2:7:end]) == (x + u, y + vscaled, z + w)
    @test (xs[5:7:end], ys[5:7:end], zs[5:7:end]) == (x + u, y + vscaled, z + w)
    @test any(!iszero, xs[4:7:end] - xs[6:7:end])
    @test d[:line_z] == repeat(q.Magnitude; inner = 7)

    ax = Chebfun.quiver(v, "--o", "numpts", 5)
    q = only(ax.children)
    (tail, markers) = ChebfunPlotsExt._ballfun_quiver_series(q, ax)
    @test q.ShowArrowHead == "off"
    @test tail[1][:linestyle] == :dash
    @test tail[1][:linewidth] == 1
    @test tail[1][:line_z] == repeat(q.Magnitude; inner = 3)
    @test markers[1][:markershape] == :circle
    @test markers[3] == (x, y, z)

    ax = Chebfun.quiver(v, ".", "numpts", 5)
    q = only(ax.children)
    @test q.ShowArrowHead == "off" && q.Marker == "none"
    @test length(only(ChebfunPlotsExt._ballfun_quiver_series(q, ax))[3][1]) == 3length(x)

    ax = quiver3(v, 0, "r", "numpts", 5)
    q = only(ax.children)
    @test q.AutoScale == "off"
    @test q.Color == [1, 0, 0]
    @test !hasproperty(q, :Magnitude)

    ax = Chebfun.quiver(v, "r--o", "numpts", 5)
    q = only(ax.children)
    @test q.Color == [1, 0, 0]
    @test q.LineStyle == "--" && q.Marker == "o"
    tail, markers = ChebfunPlotsExt._ballfun_quiver_series(q, ax)
    @test tail[1][:linestyle] == :dash
    @test tail[1][:line_z] == repeat(q.Magnitude; inner = 3)
    @test tail[1][:clims] == Tuple(ax.props.CLim)
    @test ax.props.CLim ≈ [0, 1]
    @test markers[1][:markershape] == :circle && markers[1][:seriescolor] == "#ff0000"
    @test markers[3] == (x, y, z)

    ax = Chebfun.quiver(v, "--o", "numpts", 5, "Color", "blue", "ShowArrowHead", "on")
    q = only(ax.children)
    @test q.Color == [0, 0, 1] && !hasproperty(q, :Magnitude)
    @test q.ShowArrowHead == "on"
end

@testset "ballfunv quiver argument scan" begin
    v = ballfunv(2, 3, 4)
    @test length(only(Chebfun.quiver(v, "numpts", 5.0).children).XData) == 10
    @test length(only(quiver3(v, "NuMpTs", 3.0).children).XData) == 3
    for name in ("r", "gr")
        ax = Chebfun.quiver(v, "numpts", 5, "DisplayName", name)
        q = only(ax.children)
        @test q.DisplayName == name && !hasproperty(q, :Magnitude)
        @test ax.props.CLim == [0, 1] && ax.props.CLimMode == "auto"
    end
    ax = Chebfun.quiver(v, "numpts", 5, "DisplayName", "R")
    @test ax.props.CLim ≈ [0, sqrt(29)]
    for spec in ("red", "--redO")
        ax = Chebfun.quiver(v, "numpts", 5, spec)
        q = only(ax.output)
        @test q.Color == [1, 0, 0] && hasproperty(q, :Magnitude)
    end
    ax = Chebfun.quiver(v, "numpts", 5, "R--O", "MarkerFaceColor", "red",
                       "MarkerEdgeColor", "blue", "Clipping", "off")
    q = only(ax.output)
    @test q.LineStyle == "--" && q.Marker == "o" && q.ShowArrowHead == "off"
    @test q.MarkerFaceColor == [1, 0, 0] && q.MarkerEdgeColor == [0, 0, 1]
    @test q.Clipping == "off"
    _, markers = ChebfunPlotsExt._ballfun_quiver_series(q, ax)
    @test markers[1][:markercolor] == "#ff0000" && markers[1][:markerstrokecolor] == "#0000ff"
    @test_throws Chebfun.ChebfunError("MATLAB:quiver:UnevenPvPairsCount",
        "Uneven parameter-value pairs.") Chebfun.quiver(v, "numpts", 5, "LineWidth", 2)
end

@testset "ballfunv quiver marker names and whitespace" begin
    v = ballfunv((x, y, z) -> x, (x, y, z) -> y, (x, y, z) -> z)
    for (name, shape) in (("square", :rect), ("diamond", :diamond),
                          ("pentagram", :star5), ("hexagram", :hexagon))
        ax = Chebfun.quiver(v, "numpts", 5, "--" * name)
        q = only(ax.output)
        @test q.LineStyle == "--" && q.Marker == name && q.ShowArrowHead == "off"
        tail, markers = ChebfunPlotsExt._ballfun_quiver_series(q, ax)
        @test tail[1][:linestyle] == :dash && tail[1][:line_z] == repeat(q.Magnitude; inner = 3)
        @test markers[1][:markershape] == shape && markers[3] == (q.XData, q.YData, q.ZData)
    end

    for spec in ("r ", "  r")
        ax = Chebfun.quiver(v, "numpts", 5, spec)
        q = only(ax.output)
        @test q.Color == [1, 0, 0] && q.ShowArrowHead == "on"
        @test only(ChebfunPlotsExt._ballfun_quiver_series(q, ax))[1][:line_z] ==
              repeat(q.Magnitude; inner = 7)
    end
end

@testset "ballfunv quiver filled markers" begin
    v = ballfunv((x, y, z) -> x, (x, y, z) -> y, (x, y, z) -> z)
    ax = Chebfun.quiver(v, "numpts", 5, "r--o", "filled")
    q = only(ax.output)
    @test q.Marker == "o" && q.MarkerFaceColor == "auto"
    @test q.LineStyle == "--" && q.ShowArrowHead == "off"
    tail, markers = ChebfunPlotsExt._ballfun_quiver_series(q, ax)
    @test tail[1][:line_z] == repeat(q.Magnitude; inner = 3)
    @test markers[1][:seriescolor] == "#ff0000"
    @test ax.props.CLim ≈ [0, 1]

    q = only(Chebfun.quiver(v, "numpts", 5, "r--o", "DisplayName", "filled").output)
    @test q.DisplayName == "filled" && q.MarkerFaceColor == "none"
    q = only(Chebfun.quiver(v, "numpts", 5, "r--o", "filled",
                           "DisplayName", "filled").output)
    @test q.DisplayName == "filled" && q.MarkerFaceColor == "auto"
    q = only(Chebfun.quiver(v, "numpts", 5, "FILLED", "r--o").output)
    @test q.Marker == "o" && q.MarkerFaceColor == "auto"
    q = only(Chebfun.quiver(v, "numpts", 5, "r--o", "filled",
                           "MarkerFaceColor", "blue").output)
    @test q.MarkerFaceColor == [0, 0, 1]
end

@testset "ballfunv quiver degenerate color limits" begin
    v = ballfunv(0, 0, 0)
    @test_throws Chebfun.ChebfunError("MATLAB:rulerFunctions:InvalidNumericLimits",
        "Limits must be a 2-element vector of increasing numeric values.") Chebfun.quiver(v, "numpts", 5)
    ax = Chebfun.quiver(v, "numpts", 5, "Color", [1, 0, 0])
    q = only(ax.children)
    @test q.Color == [1, 0, 0] && !hasproperty(q, :Magnitude)
    @test ax.props.CLim == [0, 1] && ax.props.CLimMode == "auto"

    ax = Chebfun.quiver(ballfunv(1e155, 0, 0), "numpts", 5)
    q = only(ax.output)
    @test ax.props.CLim == [0, Inf]
    @test all(iszero, ChebfunPlotsExt._quiver_scaled(q)[4])
end

@testset "ballfunv quiver scale precedence" begin
    v = ballfunv(2, 3, 4)
    q = only(Chebfun.quiver(v, "numpts", 5, 0, "AutoScale", "on").output)
    @test q.AutoScale == "off" && q.AutoScaleFactor == 0.9
    q = only(Chebfun.quiver(v, "numpts", 5, 4, "AutoScale", "off", "AutoScaleFactor", "3").output)
    @test q.AutoScale == "on" && q.AutoScaleFactor == 4
    q = only(Chebfun.quiver(v, "numpts", 1, 4).output)
    @test ChebfunPlotsExt._quiver_scaled(q)[4:6] == ([8], [12], [16])
end

@testset "ballfunv quiver point-list scaling" begin
    v = ballfunv((x, y, z) -> 0.2 + 0.5x, (x, y, z) -> y, (x, y, z) -> z)
    # MATLAB R2025a q.ScaleFactor, before the single-precision vertex conversion.
    for (scale, multiplier) in ((2.5, 2.5582841110715386), (0, 1.0), (-1, 1.0))
        ax = Chebfun.quiver(v, "numpts", 5, scale, ".")
        q = only(ax.children)
        @test q.AutoScale == (scale > 0 ? "on" : "off")
        _, _, (xs, ys, zs) = only(ChebfunPlotsExt._ballfun_quiver_series(q, ax))
        for (coords, delta) in zip((xs, ys, zs), (q.UData, q.VData, q.WData))
            @test coords[2:3:end] - coords[1:3:end] ≈ multiplier .* delta
        end
    end
end
