# Tests of the MATLAB graphics emulation (ChebAxes, built-in plot, set/get,
# hold, LineSpecs) and of chebfun_parsePlotStyle.  Expected values are
# MATLAB R2025a results.
using Chebfun, Test
include("setup.jl")
using .ChebfunPlotsExt: _mplot!, _mset!, _mget, _parseLineSpec, _axset!

@testset "plotting/graphics" begin
    # LineSpecs:
    @test _parseLineSpec("r--o") == ("--", "o", [1.0, 0.0, 0.0])
    @test _parseLineSpec(".-") == ("-", ".", nothing)
    @test _parseLineSpec("-.") == ("-.", nothing, nothing)
    @test _parseLineSpec("s") == (nothing, "square", nothing)
    @test _parseLineSpec("") == (nothing, nothing, nothing)
    @test _parseLineSpec("Color") === nothing
    @test _parseLineSpec("rb") === nothing

    # Built-in PLOT: splitting of the data into lines.
    ax = ChebAxes()
    @test length(_mplot!(ax, zeros(0, 0))) == 0
    @test length(_mplot!(ax, zeros(0, 0), zeros(0, 0))) == 0
    @test length(_mplot!(ax, NaN, fill(NaN, 1, 3))) == 3
    @test length(_mplot!(ax, collect(1:3), [1 2 3; 4 5 6; 7 8 9])) == 3
    hs = _mplot!(ax, collect(1:3), [1 2 3; 4 5 6; 7 8 9])
    @test hs[1].YData == [1, 4, 7]
    hs = _mplot!(ax, [1 2 3], [1 2 3; 4 5 6])
    @test length(hs) == 2 && hs[1].YData == [1, 2, 3]
    @test length(_mplot!(ax, [1 2 3], 5)) == 3
    hs = _mplot!(ax, [1 + 2im, 3 + 4im])
    @test hs[1].XData == [1, 3] && hs[1].YData == [2, 4]
    @test _mplot!(ax, [1, 2, 3])[1].XData == [1, 2, 3]

    # Default properties and LineSpecs:
    h = _mplot!(ax, 1:3, 1:3, "o")[1]
    @test (h.LineStyle, h.Marker, h.LineWidth, h.MarkerSize) == ("none", "o", 0.5, 6.0)
    @test (h.MarkerFaceColor, h.MarkerEdgeColor) == ("none", "auto")
    h = _mplot!(ax, 1:3, 1:3, "-ok")[1]
    @test (h.LineStyle, h.Marker, h.Color) == ("-", "o", [0.0, 0.0, 0.0])
    h = _mplot!(ax, 1:3, 1:3, "Color", "green", "LineWidth", 2)[1]
    @test h.Color == [0.0, 1.0, 0.0] && h.LineWidth == 2

    # Abbreviated property names (as MATLAB):
    _mset!(h, "linew", 3, "markers", 10, "lines", "--")
    @test (h.LineWidth, h.MarkerSize, h.LineStyle) == (3, 10, "--")
    _mset!(h, "Marker", "d")
    @test _mget(h, "marker") == "diamond"
    @test_throws ChebfunError _mset!(h, "deltaline", "r")
    @test_throws ChebfunError _mset!(h, "Marker", "q")

    # ColorOrder (R2025a) and ColorOrderIndex:
    ax = ChebAxes()
    hs = _mplot!(ax, 1:3, [1 2 3; 4 5 6; 7 8 9]')
    @test hs[2].Color == [0.866, 0.329, 0.0]
    @test get(ax, "ColorOrderIndex") == 4
    hs = _mplot!(ax, 1:3, 1:3, "or", 1:3, 2:4, 1:3, 3:5, "b", 1:3, 4:6)
    @test hs[2].Color == [0.866, 0.329, 0.0] && hs[4].Color == [0.521, 0.086, 0.819]

    # hold and newplot:
    ax = ChebAxes()
    _mplot!(ax, 1:3, 1:3)
    _mplot!(ax, 1:3, 1:3)
    @test length(ax.children) == 1
    hold(ax, true)
    @test ishold(ax)
    _mplot!(ax, 1:3, 1:3)
    @test length(ax.children) == 2 && ax.children[2].Color == [0.866, 0.329, 0.0]
    hold(ax, "off")
    @test !ishold(ax)

    # Axis limits: manual, and tight data limits in auto mode.
    ax = ChebAxes()
    _mplot!(ax, [0, 1, 2], [3, NaN, 5])
    @test get(ax, "xlim") == [0.0, 2.0] && get(ax, "ylim") == [3.0, 5.0]
    @test get(ax, "ylimmode") == "auto"
    _axset!(ax, "ylim", [0, 10])
    @test get(ax, "YLim") == [0.0, 10.0] && get(ax, "YLimMode") == "manual"
    @test_throws ChebfunError _axset!(ax, "xlim", [2, 2])
    _mplot!(ax, 1:3, [2, 2, 2])
    @test get(ax, "ylim") == [1.0, 3.0]
    @test length(get(ax, "Children")) == 1

    # chebfun.parsePlotStyle:
    l, p, j, d, out = chebfun_parsePlotStyle("r", "LineWidth", 2, "MarkerSize", 3, "color", "k",
                                             "jumpline", "--b", "deltaline", "none", "interval",
                                             [0, 1])
    @test l == Any["LineWidth", 2, "color", "k"]
    @test p == Any["MarkerSize", 3, "color", "k"]
    @test j == Any["LineStyle", "--", "Color", "b", "color", "k"]
    @test d == Any[]   # (as in MATLAB, the pair after 'jumpline' is skipped)
    @test out == Any["r", "deltaline", "none", "interval", [0, 1]]
    l, p, j, d, out = chebfun_parsePlotStyle("jumpline", ["b--", "LineWidth", 2])
    @test j == Any["LineStyle", "--", "Color", "b", "LineWidth", 2]
    l, p, j, d, out = chebfun_parsePlotStyle("jumpline", Any["LineStyle", "--"])
    @test j == Any["LineStyle", "--"]
    l, p, j, d, out = chebfun_parsePlotStyle("deltaline", "off", "linew", 4, "markers", 7)
    @test d == Any["LineStyle", "none"] && l == Any["linew", 4] && p == Any["markers", 7]
    l, p, j, d, out = chebfun_parsePlotStyle("deltaline", "--ro")
    @test d == Any["LineStyle", "--", "Marker", "o", "Color", "r"]
end
