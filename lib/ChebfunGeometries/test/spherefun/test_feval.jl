# Port of tests/spherefun/test_feval.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
using ChebfunCore: mnorm, ChebfunError
using ChebfunMultivariate: _sa_meshgrid as meshgrid
@testset "spherefun/feval" begin
    tol = 1000 * chebfunpref().cheb2Prefs.chebfun2eps

    # See the random number generator.
    Random.seed!(9)

    f0 = (x, y, z) -> sin(x + y * z) + 1
    f = (lam, th) -> spherefun_sphf2cartf(f0, lam, th, 0)
    g = spherefun(f)
    lambda = rand()
    theta = rand()
    @test abs(g(theta, lambda) - f(theta, lambda)) < tol

    # feval at vectors:
    lambda = rand(10)
    theta = rand(10)
    @test norm(g(theta, lambda) - f.(theta, lambda), Inf) < tol

    # feval at row vectors:
    lambda = rand(1, 10)
    theta = rand(1, 10)
    @test mnorm(g(theta, lambda) - f.(theta, lambda)) < tol

    # feval at matrices:
    lambda = rand(2, 10)
    theta = rand(2, 10)
    @test mnorm(g(theta, lambda) - f.(theta, lambda), Inf) < tol

    # feval at meshgrid:
    lambda, theta = meshgrid(rand(3))
    @test mnorm(g(theta, lambda) - f.(theta, lambda), Inf) < tol

    # feval using Cartesian coordinates
    f = (x, y, z) -> sin(x + y * z) + 1
    x = rand(1, 3)
    x = x / sqrt(sum(x .^ 2))
    y = x[1, 2]
    z = x[1, 3]
    x = x[1, 1]
    @test norm(g(x, y, z) - f(x, y, z), Inf) < tol

    # feval using Cartesian coordinates at a vector of points
    x = rand(10, 3)
    nrm = sqrt.(sum(x .^ 2, dims = 2))
    y = x[:, 2] ./ nrm
    z = x[:, 3] ./ nrm
    x = x[:, 1] ./ nrm
    @test mnorm(g(x, y, z) - f.(x, y, z), Inf) < tol

    # feval using Cartesian coordinates at a matrix of points
    x = rand(10, 3)
    y = rand(10, 3)
    z = rand(10, 3)
    nrm = sqrt.(x .^ 2 + y .^ 2 + z .^ 2)
    y = y ./ nrm
    z = z ./ nrm
    x = x ./ nrm
    @test mnorm(g(x, y, z) - f.(x, y, z), Inf) < tol

    # Check for the appropriate error flag.
    pass9 = try
        y = g(1, 1, 1)
        false
    catch ME
        ME isa ChebfunError && ME.identifier == "CHEBFUN:SPHEREFUN:FEVAL:pointsNotOnSphere"
    end
    @test pass9
end
