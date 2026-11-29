# Port of tests/diskfun/test_contour3.m (plot data only, no graphics)
using Chebfun, Test
using Chebfun: _sa_meshgrid as meshgrid
@testset "diskfun/contour3" begin
    f = diskfun((x, y) -> cos(cos(4 * x)^2 + sin(5 * y)^2))
    x = collect(-pi:0.1:pi)
    y = collect(-1:0.1:1)
    xx, yy = meshgrid(x, y)
    pass = true
    try
        contourData(f)
        contourData(f, 5)
        contourData(f, [0.4, 0.4])
        contourData(f, "numpts", 100)
        contourData(f, "pivots", "r.-")
        contourData(xx, yy, f)
    catch ME
        pass = false
    end
    @test pass
end
