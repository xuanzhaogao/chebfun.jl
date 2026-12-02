# Port of tests/diskfun/test_contour3.m
using Chebfun, Test
using Chebfun: _sa_meshgrid as meshgrid
@testset "diskfun/contour3" begin
    f = diskfun((x, y) -> cos(cos(4 * x)^2 + sin(5 * y)^2))
    x = collect(-pi:0.1:pi)
    y = collect(-1:0.1:1)
    xx, yy = meshgrid(x, y)
    @test all(ax -> ax isa ChebAxes,
              (contour3(f), contour3(f, 5), contour3(f, [0.4, 0.4]),
               contour3(f, "numpts", 100), contour3(f, "pivots", "r.-"),
               contour3(xx, yy, f)))
end
