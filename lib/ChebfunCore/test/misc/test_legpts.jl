# Port of tests/misc/test_legpts.m
# (MATLAB's row vector of weights w is a Julia Vector; w*x -> w'*x.)
using ChebfunCore, Test, LinearAlgebra

@testset "misc/legpts" begin
    # Choose a tolerance:
    tol = 1e-14

    # Test a small n (using REC)
    n = 42
    x = legpts(n)
    @test size(x) == (n,)
    x, w, v = legpts(n; nargout = 3)
    @test size(x) == (n,) && size(w) == (n,) && size(v) == (n,)
    @test abs(w' * x) < tol && abs(w' * x .^ 2 - 2 / 3) < tol
    @test abs(x[37] - 0.910959724904127) < tol
    @test abs(w[37] - 0.030479240699603) < tol
    @test abs(v[37] - 0.265155501739424) < tol

    # Test on [0, 10]:
    x, w, v = legpts(n, [0, 10]; nargout = 3)
    @test abs(w' * x - 50) < 10 * tol && abs(w' * x .^ 2 - 1000 / 3) < 100 * tol
    @test abs(x[38] - 9.694617786774941) < tol
    @test abs(w[38] - 0.127114797630565) < tol
    @test abs(v[38] + 0.202027188941007) < tol

    # Test a larger n (using ASY)
    n = 251
    x = legpts(n)
    @test size(x) == (n,)
    x, w, v = legpts(n; nargout = 3)
    @test size(x) == (n,) && size(w) == (n,) && size(v) == (n,)
    @test abs(w' * x) < tol && abs(w' * x .^ 2 - 2 / 3) < tol
    @test abs(x[37] + 0.896467746955729) < tol
    @test abs(w[37] - 0.005535005742012) < tol
    @test abs(v[37] - 0.294960654628873) < tol

    # Test on [0, 10]:
    x, w, v = legpts(n, [0, 10]; nargout = 3)
    @test abs(w' * x - 50) < 10 * tol && abs(w' * x .^ 2 - 1000 / 3) < 100 * tol
    @test abs(x[38] - 0.545685271938239) < tol
    @test abs(w[38] - 0.028372255931272) < tol
    @test abs(v[38] + 0.306176997099458) < tol

    # Test n = 1:
    x, w = legpts(1; nargout = 2)
    @test x == [0]
    @test w == [2]
    x, w = legpts(1, [-10, 3]; nargout = 2)
    @test abs((x[1] + 10) + (x[1] - 3)) < tol    # midpoint
    @test abs(w' * x + 45.5) < tol                # integrates x correctly on [-10,3].

    # Test n = 2:
    x, w = legpts(2; nargout = 2)
    @test all(abs.(x - [-1, 1] / sqrt(3)) .< tol)
    @test all(abs.(w - [1, 1]) .< tol)
    x, w = legpts(2, [-10, 3]; nargout = 2)
    @test abs(sum(w) - 13) < tol                  # integrate 1.
    @test abs(w' * x + 45.5) < tol                # integrates x on [-10,3].
    @test abs(w' * x .^ 2 - (342 + 1 / 3)) < 20 * tol   # integrate x^2 on [-10 3].
    @test abs(w' * x .^ 3 + 2479.75) < 1000 * tol       # integrate x^3 on [-10 3].
end
