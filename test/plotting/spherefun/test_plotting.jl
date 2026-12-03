# Port of tests/spherefun/test_plotting.m.
using Chebfun, Test
include("../setup.jl")
using Chebfun: contour, mexp, plot, plotEarth
@testset "spherefun/plotting" begin
    f = spherefun((lam, th) -> 1 - mexp(sin(lam) * cos(lam) * sin(th)^2))

    ax = ChebAxes()
    plot(ax, f)
    j = Int(ishold(ax))
    surf(ax, f)
    j += ishold(ax)
    contour(ax, f)
    j += ishold(ax)
    @test j == 0

    ax = plot(ChebAxes(), f)
    @test vcat(get(ax, "XLim"), get(ax, "YLim"), get(ax, "ZLim")) == [-1, 1, -1, 1, -1, 1]
    h = only(ax.output)
    data = surfData(f)
    @test (h.XData, h.YData, h.ZData, h.CData) == (data.x, data.y, data.z, data.C)
    ax = contour(ChebAxes(), f)
    @test vcat(get(ax, "XLim"), get(ax, "YLim"), get(ax, "ZLim")) == [-1, 1, -1, 1, -1, 1]

    @test plot(ChebAxes(), f, ".-") isa ChebAxes
    data = plotData(f, ".-")
    @test size(data.pivots, 2) == 3 && Chebfun.isfield(data, :colCircs)
    ax = ChebAxes()
    old = only(ChebfunMakieExt._mplot!(ax, [0], [0]))
    plot(ax, f, ".-")
    @test any(h -> h === old, ax.children)
    @test !ishold(ax)

    @test contour(ChebAxes(), f, [0, 0], "k-") isa ChebAxes
    data = contourData(f, [0, 0], "k-")
    @test !isempty(data.lines)
    @test all(L -> maximum(abs.(sum(L .^ 2, dims = 1) .- 1)) < 1e-12, data.lines)
    ax = contour(ChebAxes(), f, [0, 0], "LineWidth", 2)
    @test last(ax.children).LineWidth == 2

    z = spherefun((x, y, z) -> z)
    ax = ChebAxes()
    old = only(ChebfunMakieExt._mplot!(ax, [0], [0]))
    Chebfun.quiver(ax, z, z, z)
    @test any(h -> h === old, ax.children)
    @test !ishold(ax)

    ax = ChebAxes()
    hold(ax, true)
    ChebfunMakieExt._axset!(ax, "CLim", [-5, 10])
    plot(ax, z, "zebra")
    @test get(ax, "CLim") == [-10, 10]
    @test ishold(ax)
    ax = surf(ChebAxes(), 8 * z)
    hold(ax, true)
    plot(ax, z, "zebra")
    @test get(ax, "CLim") ≈ [-8, 8]

    @test contourData(z).levelList ≈ collect(-1.0:0.2:1.0)
    for draw in (contour, contour3)
        equator = filter(h -> h.Type == "line" && maximum(abs, h.ZData) < 1e-12,
                         draw(ChebAxes(), z).children)
        @test length(equator) == 1
        @test all(h -> h.Color ≈ [0.0704, 0.7457, 0.7258], equator)

        # The first and last requested levels have no curves but count in parula(5).
        ax = draw(ChebAxes(), z, [-2, -0.5, 0, 0.5, 2])
        lines = filter(h -> h.Type == "line", ax.children)
        @test length(lines) == 3
        @test first(lines).Color ≈ [0.2021, 0.4788, 0.9911]
        @test last(lines).Color ≈ [0.7858, 0.757275, 0.15985]
    end

    # The coastlines are the Cartesian data shipped with MATLAB Chebfun.
    ax = plotEarth(ChebAxes())
    h = only(ax.output[1])
    @test length(h.XData) == length(h.YData) == length(h.ZData) == 8553
    @test length(ax.children) == 2 && !ishold(ax)
    hold(ax, true)
    plotEarth(ax, "r--")
    @test length(ax.children) == 3 && ishold(ax)
    @test only(ax.output[1]).LineStyle == "--"
end
