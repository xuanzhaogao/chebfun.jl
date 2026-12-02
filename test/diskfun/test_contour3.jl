# Port of tests/diskfun/test_contour3.m
using Chebfun, Test
using Chebfun: _sa_meshgrid as meshgrid, contour, contourf
@testset "diskfun/contour3" begin
    f = diskfun((x, y) -> cos(cos(4 * x)^2 + sin(5 * y)^2))
    x = collect(-pi:0.1:pi)
    y = collect(-1:0.1:1)
    xx, yy = meshgrid(x, y)
    @test all(ax -> ax isa ChebAxes,
              (contour3(f), contour3(f, 5), contour3(f, [0.4, 0.4]),
               contour3(f, "numpts", 100), contour3(f, "pivots", "r.-"),
               contour3(xx, yy, f)))
    f = diskfun((x, y) -> x)
    for draw in (contour, contourf, contour3)
        ax = ChebAxes()
        C, h = draw(ax, f, [0.3, 0.3]; nargout = 2)
        @test ax.output === (C, h) && h in ax.children
        @test size(C) == (2, 361)
        @test C[:, 1] == [0.3, 360]
        @test maximum(abs, C[1, 2:end] .- 0.3) < 10eps()
        @test collect(extrema(C[2, 2:end])) ≈ [-0.9538136559892407, 0.9538136559892407]
        C, h = draw(xx, yy, f, [0.3, 0.3]; nargout = 2)
        @test !isempty(C) && h.LevelList == [0.3]
    end
end
