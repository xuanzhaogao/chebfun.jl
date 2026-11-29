# Port of tests/diskfun/test_plotting.m (plot data only, no graphics: the
# data functions must not crash and must give the axis limits [-1 1 -1 1]).
using Chebfun, Test
using Chebfun: mpower
@testset "diskfun/plotting" begin
    f = diskfun((t, r) -> mpower(r, 3) * sin(3 * t) + cos(4 * r^2), "polar")
    d1 = plotData(f)
    d2 = surfData(f)
    d3 = contourData(f)
    @test d1 isa Chebfun.MStruct && d2 isa Chebfun.MStruct && d3 isa Chebfun.MStruct
    # Check that axis limits are set properly.
    @test all(vcat(d1.xlim, d1.ylim) .== [-1, 1, -1, 1])
    @test all(d3.axis .== [-1, 1, -1, 1])
    # Simple testing that options don't crash
    d = plotData(f, ".-")
    @test d.lineStyle == "-"
    d = contourData(f, [0, 0], "k-")
    @test d.args == Any[[0, 0], "k-"]
end
