# Port of tests/spherefun/test_plotting.m.
using Chebfun, Test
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

    ax = plot(f)
    @test vcat(get(ax, "XLim"), get(ax, "YLim"), get(ax, "ZLim")) == [-1, 1, -1, 1, -1, 1]
    defaults, attributes, coordinates = only(Chebfun._plots_allseries(ax))
    @test attributes[:seriestype] == :surface
    @test coordinates == (ax.output[1].XData, ax.output[1].YData, ax.output[1].ZData)
    @test defaults[:fill_z] == ax.output[1].CData
    ax = contour(f)
    @test vcat(get(ax, "XLim"), get(ax, "YLim"), get(ax, "ZLim")) == [-1, 1, -1, 1, -1, 1]

    @test plot(f, ".-") isa ChebAxes
    @test contour(f, [0, 0], "k-") isa ChebAxes
    ax = contour(f, [0, 0], "LineWidth", 2)
    @test last(ax.children).LineWidth == 2

    # The coastlines are the Cartesian data shipped with MATLAB Chebfun.
    ax = plotEarth()
    h = only(ax.output[1])
    @test length(h.XData) == length(h.YData) == length(h.ZData) == 8553
    @test length(ax.children) == 2 && !ishold(ax)
    hold(ax, true)
    plotEarth(ax, "r--")
    @test length(ax.children) == 3 && ishold(ax)
    @test only(ax.output[1]).LineStyle == "--"
end
