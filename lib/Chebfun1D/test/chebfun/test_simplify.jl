# Port of tests/chebfun/test_simplify.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: mnorm

@testset "chebfun/simplify" begin
    pref = chebfunpref()

    # Generate a few random points to use as test values.
    seedRNG(6178)
    x = 2 .* rand(100) .- 1

    # Check simplification
    tol = pref.chebfuneps
    op = x -> [1 / (1 + 10 * (x - 0.1)^2) 1e-7 / (1 + 30 * (x - 0.1)^2)]
    f = chebfun(x -> op(x), [-1, 1], pref)
    f2 = simplify(f)
    @test mnorm(f(x) - f2(x), Inf) < 1e1 * tol * mnorm(f(x), Inf)

    # Check simplification with user defined tol
    tol = 1e4 * pref.chebfuneps
    f2 = simplify(f, tol)
    @test mnorm(f(x) - f2(x), Inf) < 1e1 * tol * mnorm(f(x), Inf)

    # Check simplification with globaltol flag
    tol = pref.chebfuneps
    f2 = simplify(f, tol, "globaltol")
    @test length(f2) < 0.7 * length(f)
end
