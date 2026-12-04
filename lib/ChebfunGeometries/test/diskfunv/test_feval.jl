# Port of tests/diskfunv/test_feval.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "diskfunv/feval" begin
    tol = 1000 * chebfunpref().cheb2Prefs.chebfun2eps
    # See the random number generator.
    Random.seed!(9)
    # feval in Cartesian coordinates at one point
    f = (x, y) -> sin(x + y) + 1
    g = (x, y) -> cos(x + y) + 1
    u = diskfunv(f, g)
    uexact = (x, y) -> permutedims(hcat(f.(x, y), g.(x, y)))
    x = rand(1, 2); x = x / sqrt(sum(x .^ 2))
    y = x[1, 2]; x = x[1, 1]
    @test norm(vec(u(x, y)) - [f(x, y), g(x, y)], Inf) < tol
    # feval in Cartesian coordinates at a vector of points
    x = rand(10, 2); nrm = sqrt.(sum(x .^ 2, dims = 2))
    y = x[:, 2] ./ nrm; x = x[:, 1] ./ nrm
    @test opnorm(u(x, y) - uexact(vec(x), vec(y)), Inf) < tol
    # feval in polar coordinates at one point
    f = (x, y) -> sin(x + y) + 1
    g = (x, y) -> cos(x + y) + 1
    u = diskfunv(f, g)
    fp = (th, r) -> diskfun_pol2cartf(f, th, r)
    gp = (th, r) -> diskfun_pol2cartf(g, th, r)
    th = 2 * rand() - 1
    rad = pi * (2 * rand() - 1)
    # (rad may lie off the disk for other random draws: MATLAB's draws after
    # rng(9), th = 2*rand-1, rad = pi*(2*rand-1), are used.)
    th = reinterpret(Float64, 0x3fe4caad7d1dd5f2)    # 0.64974092900109626
    rad = reinterpret(Float64, 0xbfcb9c6dcc52bdc7)   # -0.21571133114546923
    @test norm(vec(u(th, rad, "polar")) - [fp(th, rad), gp(th, rad)], Inf) < tol
    # feval in polar coordinates at a vector of points
    th = pi .* (2 .* rand(10) .- 1)
    rad = 2 .* rand(10) .- 1
    @test opnorm(u(th, rad, "polar") - permutedims(hcat(fp.(th, rad), gp.(th, rad))), Inf) < tol
    # Check for the appropriate error flag.
    try
        y = u(1, 2)
        @test false
    catch ME
        @test ME isa ChebfunError && ME.identifier == "CHEBFUN:DISKFUN:FEVAL:pointsNotOnDisk"
    end
end
