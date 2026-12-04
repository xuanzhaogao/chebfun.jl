# Port of tests/chebop/test_multOutputs_simplify.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/multOutputs_simplify" begin
    # Check that simplify gets called at the end of solving systems

    ## Call with multiple outputs
    # Linear chebop with two variables
    L = chebop((t, u, v) -> [diff(u, 2) + u; diff(v, 2) + 100 * v], [0, 10])
    L.lbc = (u, v) -> [u - 1; diff(u); v - 1; diff(v)]
    # Solve with two outputs
    u, v = mldivide(L, 0; nargout = 2)
    # Their lengths should not be the same
    @test length(u) != length(v)

    ## Call with single output, should still be of same length
    uv = L \ 0
    @test length(uv[1]) == length(uv[2])

    ## Compare with previous outputs using deal
    u2, v2 = deal(uv)

    @test length(u) == length(u2) && length(v) == length(v2)
end
