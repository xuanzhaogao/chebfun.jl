# Port of tests/misc/test_randnfunsphere.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "misc/randnfunsphere" begin
    pref = chebfunpref()

    # (MATLAB: rng(0); the Julia random numbers differ, the checks are
    # statistical or structural.)
    Random.seed!(0)
    f = randnfunsphere(0.2)
    @test abs(mean2(f .^ 2) - 1) < 0.1
    @test abs(mean2(f)) < 0.1

    f = randnfunsphere(1e6)
    @test norm(diff(f), "fro") < 1e-4

    f = randnfunsphere(3.1)
    @test rank(f) == 4

    f = randnfunsphere(3.1, "mono")
    @test rank(f) == 3
end
