# Port of tests/misc/test_bary.m
using ChebfunCore, Test, LinearAlgebra, Random
using ChebfunCore: linspace

@testset "misc/bary" begin
    # Generate a few random points in [-1 1] to use as test values.
    seedRNG(7681)
    xr = 2 .* rand(1000) .- 1

    xr_row = reshape(xr, 1, :)
    xr_mtx = reshape(xr, 100, 10)
    xr_3mtx = reshape(xr, 10, 10, 10)

    # Set an error tolerance.
    tol = 1.0e-14

    # Check evaluation for a scalar polynomial.
    p = x -> x .^ 4 .- 2 .* x .^ 3 .+ 3 .* x .^ 2 .- 2 .* x .+ 1

    xk, _, vk = chebpts(16; nargout = 3)
    @test norm(p(xr) - bary(xr, p(xk), xk, vk), Inf) < tol
    @test norm(p(xr[1]) - bary(xr[1], p(xk), xk, vk), Inf) < tol

    xk, _, vk = chebpts(16, 1; nargout = 3)
    @test norm(p(xr) - bary(xr, p(xk), xk, vk), Inf) < tol
    @test norm(p(xr[1]) - bary(xr[1], p(xk), xk, vk), Inf) < tol

    # Check row vector and matrix input with scalar polynomial.
    xk, _, vk = chebpts(16; nargout = 3)
    difference = p(xr_row) - bary(xr_row, p(xk), xk, vk)
    @test norm(vec(difference), Inf) < tol
    difference = p(xr_mtx) - bary(xr_mtx, p(xk), xk, vk)
    @test norm(vec(difference), Inf) < tol
    difference = p(xr_3mtx) - bary(xr_3mtx, p(xk), xk, vk)
    @test norm(vec(difference), Inf) < tol

    # Check evaluation for an array of two polynomials.
    q1 = x -> x .^ 4 .- 2 .* x .^ 3 .+ 3 .* x .^ 2 .- 2 .* x .+ 1
    q2 = x -> 2 .* x .^ 4 .- 3 .* x .^ 3 .+ x .^ 2 .- 5 .* x .+ 2
    q = x -> [q1(x) q2(x)]

    xk, _, vk = chebpts(16; nargout = 3)
    difference = q(xr) - bary(xr, q(xk), xk, vk)
    @test norm(vec(difference), Inf) < tol
    difference = q(xr[1]) - bary(xr[1], q(xk), xk, vk)
    @test norm(vec(difference), Inf) < tol

    xk, _, vk = chebpts(16, 1; nargout = 3)
    difference = q(xr) - bary(xr, q(xk), xk, vk)
    @test norm(vec(difference), Inf) < tol
    difference = q(xr[1]) - bary(xr[1], q(xk), xk, vk)
    @test norm(vec(difference), Inf) < tol

    # Check row vector and matrix input with array of polynomials.
    xk, _, vk = chebpts(16; nargout = 3)
    for x in (xr_row, xr_mtx, xr_mtx[1:3, 1:4])
        expected = q(x)
        actual = bary(x, q(xk), xk, vk)
        @test size(actual) == size(expected)
        @test norm(vec(expected - actual), Inf) < tol
    end
    @test_throws ChebfunCore.ChebfunError(
        "CHEBFUN:bary:evalArrayAtNDArray",
        "BARY does not support evaluation of vectors of polynomials at inputs with more than two dimensions.",
    ) bary(xr_3mtx, q(xk), xk, vk)
    matrix_points = xr_mtx[1:3, 1:4]
    @test bary(matrix_points, [2.0 5.0]) == repeat([2.0 5.0], 12, 1)
    @test bary(matrix_points, [2.0]) == fill(2.0, 12, 1)

    xk = [-1.0, 0.0, 1.0]
    vk = [0.5, -1.0, 0.5]
    samples = [NaN 1.0; 0.0 0.0; 1.0 1.0]
    y = bary(0.3, samples, xk, vk)
    @test isnan(y[1, 1]) && abs(y[1, 2] - 0.09) < tol
    for copies in (1, 3) # Exercise both loop orderings.
        x = repeat([-1.0, 0.0, 0.3, 1.0], copies)
        y = bary(x, samples, xk, vk)
        offnode = x .== 0.3
        @test isequal(y[.!offnode, :], repeat(samples, copies, 1))
        @test all(isnan, y[offnode, 1])
        @test all(abs.(y[offnode, 2] .- 0.09) .< tol)
    end
    node_matrix = repeat(xk, 1, 4)
    @test isequal(bary(node_matrix, [NaN 1.0; 0.0 NaN; 1.0 1.0], xk, vk), fill(NaN, 12, 2))
    @test isequal(bary(node_matrix, samples[:, 1], xk, vk), fill(NaN, 12, 1))

    # Make sure (a smaller version of) the example from the file doesn't crash.
    ok = try
        x = chebpts(181)
        f = 1 ./ (1 .+ 25 .* x .^ 2)
        xx = linspace(-1, 1, 100)
        XX = [xx[j] for i in 1:100, j in 1:100]
        YY = [xx[i] for i in 1:100, j in 1:100]
        ff = bary(XX .+ im .* YY, f)
        true
    catch
        false
    end
    @test ok
end
