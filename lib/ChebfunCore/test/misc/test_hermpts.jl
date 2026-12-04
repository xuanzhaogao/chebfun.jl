# Port of tests/misc/test_hermpts.m
using ChebfunCore, Test, LinearAlgebra

@testset "misc/hermpts" begin
    # Choose a tolerance:
    tol = 10 * chebfunpref().chebfuneps

    # Test a small n (using REC)
    n = 42
    x = hermpts(n)
    @test size(x) == (n,)
    x, w, v = hermpts(n; nargout = 3)
    # (MATLAB's row vector w is returned as a Vector.)
    @test size(x) == (n,) && size(w) == (n,) && size(v) == (n,)
    @test abs(dot(w, x)) < tol && abs(dot(w, x .^ 2) - sqrt(pi) / 2) < tol
    @test abs(x[37] - 5.660357581283058) < 10 * tol
    @test abs(w[17] - 0.032202101288908) < tol
    @test abs(v[17] - 0.311886101735772) < tol

    # Test a larger n (using ASY)
    n = 251
    x = hermpts(n)
    @test size(x) == (n,)
    x, w, v = hermpts(n; nargout = 3)
    @test size(x) == (n,) && size(w) == (n,) && size(v) == (n,)
    @test abs(dot(w, x)) < tol && abs(dot(w, x .^ 2) - sqrt(pi) / 2) < 300 * tol
    @test abs(x[37] - -13.292221459334638) < 4 * tol
    @test abs(w[123] - 0.117419270715955) < 10 * tol
    @test abs(v[123] - 0.915560323259764) < 100 * tol

    # Test on 'prob':
    x2, w2, v2 = hermpts(n, "prob"; nargout = 3)
    @test norm(x .- x2 ./ sqrt(2), Inf) < tol
    @test norm(w .- w2 ./ sqrt(2), Inf) < tol

    x3, w3, v3 = hermpts(n, "phys"; nargout = 3)
    @test norm(x .- x3, Inf) == 0
    @test norm(w .- w3, Inf) == 0
end
