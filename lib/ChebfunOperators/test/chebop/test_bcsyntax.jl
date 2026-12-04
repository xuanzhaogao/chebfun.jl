# Port of tests/chebop/test_bcsyntax.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/bcsyntax" begin
    # Test whether the various syntaxes for BC settings are valid. They are NOT
    # checked for correctness.
    # TAD, 12 May 2014

    ChebfunCore.warning_off("CHEBFUN:CHEBOP:parseBC:keywordbc")

    N = chebop(u -> diff(u, 2) - exp(u))
    N.lbc = 1
    N.rbc = u -> diff(u) - 2

    N = chebop(u -> diff(u, 2) - exp(u))
    N.bc = u -> [u(0) - 1 sum(u)]

    N = chebop(u -> diff(u, 3) - exp(u))
    N.lbc = "dirichlet"
    N.rbc = Any[1, "neumann"]    # MATLAB cell {1, 'neumann'}
    N.bc = u -> u(0) - 1

    @test true

    ChebfunCore.warning_on("CHEBFUN:CHEBOP:parseBC:keywordbc")
end
