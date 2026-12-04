# Port of tests/chebop/test_diff.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/diff" begin
    # Checks if the differentiation chebop is equivalent to differentiating
    # a chebfun.
    # NOTE: Taken from V4 test chebop_diff.
    pref = cheboppref()
    tol = 1e-10

    ##
    d = [-3, -1.5]
    D = chebop(u -> diff(u), d)
    f = chebfun(x -> exp(sin(x)^2 + 2), d)
    @test norm(D * f - diff(f)) < tol

    L, res, isLinear = linearize(D; nargout = 3)
    @test all(isLinear)

    ##
    D2 = pi * chebop(u -> diff(u, 2), d)
    f = chebfun(x -> exp(sin(x)^2 + 2), d)
    @test norm(D2 * f - pi * diff(f, 2)) < tol

    L, res, isLinear = linearize(D; nargout = 3)
    @test all(isLinear)
end
