# Port of tests/chebmatrix/test_plotcoeffs.m (the PLOTCOEFFS data function of
# the plotting component).
using Chebfun, Test, LinearAlgebra
include("../setup.jl")

@testset "chebmatrix/plotcoeffs" begin
    d = [-2, 2]
    x = chebfun(x -> x, d)

    cm1 = [sin(x - 0.32); cos(100 * (x + 0.3)); 3 * tanh(50 * sin(x - 0.2))]
    cm2 = [sin(x - 0.32) cos(100 * (x + 0.3)); 3*tanh(50 * sin(x - 0.2)) 4*sin(40 * (x + 0.25))]
    cm3 = [sin(x - 0.32); cos(100 * (x + 0.3)); 3]
    cm4 = [sin(x - 0.32) 100; 3 4*sin(x + 0.25)]
    @test size(cm1) == (3, 1) && size(cm3) == (3, 1)

    # (MATLAB's doesNotCrash rethrows errors.)
    for cm in (cm1, cm2, cm3, cm4)
        ax = plotcoeffs(ChebAxes(), cm)
        @test ax isa ChebAxes && length(ax.output[1]) == length(cm.blocks)
    end
    # The coefficients of each block:
    ax = plotcoeffs(ChebAxes(), cm1)
    @test ax.output[1][1].YData == vec(abs.(Chebfun.chebcoeffs(sin(x - 0.32))))
end
