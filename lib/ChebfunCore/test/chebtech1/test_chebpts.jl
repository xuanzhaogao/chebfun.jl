# Port of tests/chebtech1/test_chebpts.m
# (MATLAB returns the quadrature weights as a 1 x n row; the Julia port
# returns a Vector, so the size checks on w check its length.)
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: chebpts, mnorm

@testset "chebtech1/chebpts" begin
    T = ChebTech1
    # Set a tolerance (pref.chebfuneps doesn't matter)
    tol = 10 * eps()

    # Test that n = 0 returns empty results:
    x, w, v = chebpts(T, 0; nargout = 3)
    @test isempty(x) && isempty(w) && isempty(v)

    # Test n = 1:
    x, w, v = chebpts(T, 1; nargout = 3)
    @test x == [0] && w == [2] && v == [1]

    # Test that when n = 2, x = v = [-1/sqrt(2) ; 1/sqrt(2)] and w = [1, 1]:
    x = chebpts(T, 2)
    @test size(x) == (2,) && mnorm(x - [-1 / sqrt(2); 1 / sqrt(2)], Inf) < tol
    _, w = chebpts(T, 2; nargout = 2)
    @test length(w) == 2 && all(w .== [1, 1])
    _, _, v = chebpts(T, 2; nargout = 3)
    @test size(v) == (2,) && mnorm(v - [-1 / sqrt(2); 1 / sqrt(2)], Inf) < tol

    # Test that n = 3 returns the right points:
    x = chebpts(T, 3)
    @test size(x) == (3,) && mnorm(x - [-sqrt(3) / 2; 0; sqrt(3) / 2], Inf) < tol
    _, w = chebpts(T, 3; nargout = 2)
    @test length(w) == 3 && mnorm(w - [4 / 9, 10 / 9, 4 / 9], Inf) < tol
    _, _, v = chebpts(T, 3; nargout = 3)
    @test size(v) == (3,) && mnorm(v - [0.5; -1; 0.5], Inf) < tol

    # Test that n = 129 returns vectors of the correct size:
    n = 129
    x, w, v = chebpts(T, n; nargout = 3)
    @test size(x) == (n,) && length(w) == n && size(v) == (n,)
    # and that the nodes are symmetric:
    @test mnorm(x[1:div(n - 1, 2)] + x[n:-1:div(n + 3, 2)], Inf) < tol
    @test x[div(n + 1, 2)] < tol
end
