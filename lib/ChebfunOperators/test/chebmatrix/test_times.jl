# Port of tests/chebmatrix/test_times.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebmatrix/times" begin
    pref = chebfunpref()

    #% This test comers from #806.
    x = chebfun(x -> x, pref)
    xMat = [x 2*x; 3*x 4*x]
    A = [1 2; 3 4] * xMat
    B = [7*x 10*x; 15*x 22*x]
    @test norm(A - B) < 1e-10

    #% Test from #1013.
    f = chebmatrix([sin(x) cos(x)])
    g = [2 3] .* f
    @test numColumns(g[1]) == 1
    @test norm(g[1] - 2 * sin(x)) + norm(g[2] - 3 * cos(x)) == 0

    # Make sure addition of the CHEBMATRIX objects is OK.
    h = f + g
    @test norm(h[1] - 3 * sin(x)) + norm(h[2] - 4 * cos(x)) == 0

    # Pointwise products require identical block shapes after conversion.
    wider = [x x.^2 x.^3]
    unequal = ChebfunError("MATLAB:cellfun:UnequalSize",
                           "All of the input arguments must be of the same size and shape.")
    @test_throws unequal f .* wider
    @test_throws unequal wider .* f
end
