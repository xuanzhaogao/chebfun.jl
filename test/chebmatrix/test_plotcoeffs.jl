# Port of tests/chebmatrix/test_plotcoeffs.m
# CHEBMATRIX/PLOTCOEFFS belongs to the plotting component (not ported yet).
using Chebfun, Test, LinearAlgebra

@testset "chebmatrix/plotcoeffs" begin
    d = [-2, 2]
    x = chebfun(x -> x, d)
    cm1 = [sin(x - 0.32); cos(100 * (x + 0.3)); 3 * tanh(50 * sin(x - 0.2))]
    cm3 = [sin(x - 0.32); cos(100 * (x + 0.3)); 3]
    @test size(cm1) == (3, 1) && size(cm3) == (3, 1)
    # needs plotting: plotcoeffs for CHEBMATRIX
    @test_broken isdefined(Chebfun, :plotcoeffs)
end
