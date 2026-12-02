# Port of tests/diskfun/test_plotting.m
using Chebfun, Test
using Chebfun: mpower, plot, contour
@testset "diskfun/plotting" begin
    f = diskfun((t, r) -> mpower(r, 3) * sin(3 * t) + cos(4 * r^2), "polar")
    @test !ishold(plot(f)) && !ishold(surf(f)) && !ishold(contour(f))
    ax = plot(f)
    @test [get(ax, "xlim"); get(ax, "ylim")] == [-1, 1, -1, 1]
    ax = contour(f)
    @test [get(ax, "xlim"); get(ax, "ylim")] == [-1, 1, -1, 1]
    @test plot(f, ".-") isa ChebAxes
    @test contour(f, [0, 0], "k-") isa ChebAxes
end
