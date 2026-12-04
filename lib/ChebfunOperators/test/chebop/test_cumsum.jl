# Port of tests/chebop/test_cumsum.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/cumsum" begin
    # Check if the indefinite integral chebop works.
    # NOTE: Taken from V4 test chebop_cumsum
    pref = cheboppref()
    tol = 1e-10

    d = [4, 5.6]
    Q = chebop(u -> cumsum(u), d)
    f = chebfun(x -> exp(sin(x)^2 + 2), d)
    @test norm(Q * f - cumsum(f)) < tol

    L, res, isLinear = linearize(Q; nargout = 3)
    @test all(isLinear)
end
