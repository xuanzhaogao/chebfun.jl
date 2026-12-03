using Chebfun, Test, LinearAlgebra, Random
include("../setup.jl")
using Chebfun: linspace, _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_contour.m (plot data only: the graphics belong
# to the plotting component).
@testset "chebfun2/contour" begin
    f = chebfun2((x, y) -> cos(x * y))
    x = collect(-1:0.1:1)
    xx, yy = meshgrid(x)
    pass = true
    try
        contourData(f)
        contourData(f, 5)
        contourData(f, [0, 0])
        contourData(f, "numpts", 100)
        contourData(f, "pivots", "r.-")
        contourData(xx, yy, f)
        contourData(f, "pivots", ".")
    catch ME
        pass = false
    end
    @test pass
end

@testset "chebfun2/mapped contour samples" begin
    x, y = chebfun2((x, y) -> x), chebfun2((x, y) -> y)
    for (draw, span) in ((Chebfun.contour, 0.5), (contour3, 0.5), (Chebfun.contourf, 1.0))
        ax = draw(x / 2, y / 2, x, "LineWidth", 0.5)
        h = only(ax.output)
        @test size(h.ZData) == (200, 200)
        @test extrema(h.XData) == extrema(h.YData) == (-0.5, 0.5)
        @test extrema(h.ZData) == (-span, span)
        @test maximum(abs, h.ZData .- (2span) .* h.XData) <= 4eps()
        if draw === contour3
            series = ChebfunPlotsExt._plots_series(h, ax)
            @test !isempty(series) && all(s -> s[2][:seriestype] == :path3d &&
                                          first(s[3][3]) in h.LevelList, series)
        end
    end
end
