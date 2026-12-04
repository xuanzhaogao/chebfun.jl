# Port of tests/chebmatrix/test_subsassgn.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebmatrix/subsassgn" begin
    #% See #2280
    V = chebmatrix(Any[1 2])

    # MATLAB V(1) = pi:
    V = subsasgn(V, "()", 1, pi)
    @test V[1] == pi

    # MATLAB V{1} = -pi:
    V[1] = -pi
    @test V[1] == -pi
end
