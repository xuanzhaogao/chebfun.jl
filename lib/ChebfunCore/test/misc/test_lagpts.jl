# Port of tests/misc/test_lagpts.m
using ChebfunCore, Test, LinearAlgebra

@testset "misc/lagpts" begin
    # Choose a tolerance:
    tol = 1e3 * chebfunpref().chebfuneps

    # Test a small n (using GQ)
    n = 42
    x = lagpts(n)
    @test size(x) == (n,)
    x, w, v = lagpts(n; nargout = 3)
    # (MATLAB's row vector w is returned as a Vector.)
    @test size(x) == (n,) && size(w) == (n,) && size(v) == (n,)

    @test (abs(dot(w, x) - 1) <= tol) && (abs(dot(w, x .^ 2) - 2) <= tol)
    @test abs(x[37] - 98.388267163326702) < tol
    @test abs(w[7] - 0.055372813167092) < tol
    @test abs(v[17] - 0.002937421407003) < tol

    # Test a larger n (using ASY)
    n = 251
    x = lagpts(n)
    @test size(x) == (n,)
    x, w, v = lagpts(n; nargout = 3)
    @test size(x) == (n,) && size(w) == (n,) && size(v) == (n,)
    @test abs(dot(w, x) - 1) < 100 * tol && abs(dot(w, x .^ 2) - 2) < 100 * tol
    @test abs(x[37] - 13.309000189442097) < tol
    @test abs(w[3] - 0.050091759039996) < tol
    @test abs(v[3] - 0.214530194346947) < 10 * tol

    # Test a different interval (using GQ)
    n = 42
    x, w, v = lagpts(n, [1, Inf]; nargout = 3)
    e = exp(1)
    @test abs(dot(w, x) - 2 / e) < tol && abs(dot(w, x .^ 2) - 5 / e) < tol

    # Put the inf on the left:
    x, w, v = lagpts(n, [-Inf, -1]; nargout = 3)
    e = exp(1)
    @test abs(dot(w, x) + 2 / e) < tol && abs(dot(w, x .^ 2) - 5 / e) < tol
end
