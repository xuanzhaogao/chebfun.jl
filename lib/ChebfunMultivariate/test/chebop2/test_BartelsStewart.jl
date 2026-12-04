# Port of tests/chebop2/test_BartelsStewart.m
# The random matrices are MATLAB's (rng(0); rand(n)), reproduced by
# matlab_rand.jl: the errors depend on the conditioning of the random draws
# (in MATLAB itself about 40% of random 10 x 10 draws fail the first check).
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: mnorm
include(joinpath(@__DIR__, "matlab_rand.jl"))
@testset "chebop2/BartelsStewart" begin
    # Test generalized Sylvester matrix equation solver
    pref = chebfunpref()
    tol = 1e4 * pref.cheb2Prefs.chebfun2eps

    n = 10
    rng = _chebop2_mt_seed(0)
    @test matlab_rand(_chebop2_mt_seed(0), 1)[1] == 0.8147236863931789   # MATLAB's first rand
    A = matlab_rand(rng, n)
    B = matlab_rand(rng, n)
    C = matlab_rand(rng, n)
    D = matlab_rand(rng, n)
    X = matlab_rand(rng, n)

    E = A * X * transpose(B) + C * X * transpose(D)

    Y = chebop2_bartelsStewart(A, B, C, D, E, 0, 0)
    @test mnorm(Y - X) < tol

    A = matlab_rand(rng, n) + im * matlab_rand(rng, n)
    B = matlab_rand(rng, n) + im * matlab_rand(rng, n)
    C = matlab_rand(rng, n) + im * matlab_rand(rng, n)
    D = matlab_rand(rng, n) + im * matlab_rand(rng, n)
    X = matlab_rand(rng, n) + im * matlab_rand(rng, n)

    E = A * X * transpose(B) + C * X * transpose(D)

    Y = chebop2_bartelsStewart(A, B, C, D, E, 0, 0)
    @test mnorm(Y - X) < 10 * tol

    tol = 1000 * tol
    n = 100
    rng = _chebop2_mt_seed(0)
    A = matlab_rand(rng, n)
    B = matlab_rand(rng, n)
    C = matlab_rand(rng, n)
    D = matlab_rand(rng, n)
    X = matlab_rand(rng, n)

    E = A * X * transpose(B) + C * X * transpose(D)

    Y = chebop2_bartelsStewart(A, B, C, D, E, 0, 0)
    @test mnorm(Y - X) < 10 * tol

    A = matlab_rand(rng, n) + im * matlab_rand(rng, n)
    B = matlab_rand(rng, n) + im * matlab_rand(rng, n)
    C = matlab_rand(rng, n) + im * matlab_rand(rng, n)
    D = matlab_rand(rng, n) + im * matlab_rand(rng, n)
    X = matlab_rand(rng, n) + im * matlab_rand(rng, n)

    E = A * X * transpose(B) + C * X * transpose(D)

    Y = chebop2_bartelsStewart(A, B, C, D, E, 0, 0)
    @test mnorm(Y - X) < 10 * tol
end
