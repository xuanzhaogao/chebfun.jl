# Port of tests/chebmatrix/test_waterfall.m
# CHEBMATRIX/WATERFALL belongs to the plotting component (not ported yet).
using Chebfun, Test, LinearAlgebra

@testset "chebmatrix/waterfall" begin
    Q = chebmatrix(Any[chebfun(x -> sin(pi * x)) chebfun(x -> sin(pi * (x - 0.3))) chebfun(x -> sin(pi * (x - 0.6)))])
    @test size(Q) == (1, 3)
    # needs plotting: waterfall for CHEBMATRIX
    @test_broken isdefined(Chebfun, :waterfall)
end
