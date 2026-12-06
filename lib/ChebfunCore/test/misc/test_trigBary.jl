# Port of tests/misc/test_trigBary.m
using ChebfunCore, Test, LinearAlgebra, Random
using ChebfunCore: prztrig

@testset "misc/prztrig half-period support point" begin
    pol, res, zer = prztrig(Float64[0, pi], [2.0, 4.0], [1.0, 3.0], "even")
    order = sortperm(real.(pol))
    @test norm(pol[order] - [pi / 3, 5pi / 3], Inf) < 100eps()
    @test norm(res[order] - [sqrt(3) / 2, -sqrt(3) / 2], Inf) < 100eps()
    @test norm(zer[sortperm(real.(zer))] - [0.775193373310361, 5.50799193386923], Inf) < 100eps()
end

@testset "misc/trigBary" begin
    # Generate a few random points in [-1 1] to use as test values.
    seedRNG(3453)
    xr = 2 .* rand(1000) .- 1

    # Set an error tolerance.
    tol = 1.0e-12

    # Check evaluation for a trigonometric polynomial.
    p1 = x -> cos.(4 * pi .* x) .- 2 .* sin.(3 * pi .* x) .+ 3 .* sin.(2 * pi .* x) .- 2 .* cos.(pi .* x) .+ 1

    xk = trigpts(10, [-1, 1])
    y = trigBary(xr, p1(xk), xk, [-1, 1])
    @test norm(p1(xr) - y, Inf) < tol

    xk = trigpts(1001, [-1, 1])
    y = trigBary(xr, p1(xk), xk, [-1, 1])
    @test norm(p1(xr) - y, Inf) < tol

    # Test interpolation:
    xk = trigpts(10, [-1, 1])
    y = trigBary(xk, p1(xk), xk, [-1, 1])
    @test norm(p1(xk) - y, Inf) < tol

    xk = chebpts(8, [-1, 1], 1)
    p2 = x -> 2 .* sin.(3 * pi .* x) .+ 3 .* sin.(2 * pi .* x) .- 2 .* cos.(pi .* x) .+ 1
    y = trigBary(xr, p2(xk), xk, [-1, 1])
    @test norm(p2(xr) - y, Inf) < tol

    ##
    # Check evaluation for an array of two polynomials.
    q = x -> [0.45 .+ sin.(pi .* x) 0.32 .+ sin.(pi .* x) .+ cos.(2 * pi .* x)]
    tol = 1e-10
    xk = -2 .+ 4 .* rand(8)
    xr = -2 .+ 4 .* rand(100)
    difference = q(xr) - trigBary(xr, q(xk), xk, [-2, 2])
    @test norm(vec(difference), Inf) < tol

    # Test interpolation:
    difference = q(xk) - trigBary(xk, q(xk), xk, [-2, 2])
    @test norm(vec(difference), Inf) < tol

    # Test trigBaryWeights():
    n = 2500
    w = trigBaryWeights(sort(rand(n)))
    @test length(w) == n

    # Check for #1743.
    xk = [-1, (-1 / 3 - eps()), (1 / 3 - eps()), 1]
    fvals = [1, 1, 1, 1 + eps()]
    dom = [-pi, pi]
    y = trigBary(2, fvals, xk, dom)
    @test !isinf(y) && !isnan(y) && (abs(y - 1) < 10 * eps())

    # Check for #1744.
    w = trigBaryWeights(collect(range(-1, 1; length = 4)))
    w_ex = [0.38883657630910357, -1.0, 1.0, -0.38883657630910357]
    err = norm(abs.(w) - abs.(w_ex), Inf)
    tol = 10 * eps()
    @test err < tol
end
