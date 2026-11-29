# Port of tests/spherefun/test_plotting.m (plot data only: plotData,
# surfData and contourData compute the data that MATLAB plots; the checks of
# the HOLD state of the figure are graphics-only and are replaced by checks of
# the axis limits in the data).
using Chebfun, Test, LinearAlgebra, Random
using Chebfun: mexp
@testset "spherefun/plotting" begin
    f = spherefun((lam, th) -> 1 - mexp(sin(lam) * cos(lam) * sin(th)^2))

    # plot, surf and contour run:
    d1 = plotData(f)
    d2 = surfData(f)
    d3 = contourData(f)
    @test d1 isa Chebfun.MStruct && d2 isa Chebfun.MStruct && d3 isa Chebfun.MStruct

    # The axis is the unit cube:
    d = plotData(f)
    @test all((vcat(d.lim, d.lim, d.lim) - [-1, 1, -1, 1, -1, 1]) .== 0)
    d = contourData(f)
    @test all((vcat(d.lim, d.lim, d.lim) - [-1, 1, -1, 1, -1, 1]) .== 0)

    # Pivot plot:
    d = plotData(f, ".-")
    @test size(d.pivots, 2) == 3 && Chebfun.isfield(d, :colCircs)

    # Zero contour:
    d = contourData(f, [0, 0], "k-")
    @test all(L -> maximum(abs.(sum(L .^ 2, dims = 1) .- 1)) < 1e-12, d.lines)
end
