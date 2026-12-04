# Port of tests/chebfun/test_constructor_equi.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: vscale, linspace, mnorm

@testset "chebfun/constructor_equi" begin
    # Generate a few random points to use as test values.
    seedRNG(6178)
    xx = 2 .* rand(100) .- 1

    # ATs original quasimatrix case, the following should return a quasimatrix
    # of size [-1,1] x 10 with constant-valued columns:
    f = x -> cos.(x)
    x = linspace(-1, 1, 10)
    v = permutedims(f(x))       # a 1 x 10 row, as in MATLAB
    g = chebfun(v, "equi")
    @test isequal(size(g), (Inf, 10)) &&
          mnorm(g(xx, :) .- repeat(v, 100, 1)) < 10 * maximum(vscale(g)) * eps()

    # Equi should work with short columns:
    g = chebfun(vec(v[1:3]), "equi")
    @test isequal(size(g), (Inf, 1))

    # Equi should work with shorter columns:
    g = chebfun(vec(v[1:2]), "equi")
    @test isequal(size(g), (Inf, 1))

    # Equi should work with matrices:
    g = chebfun(repeat(permutedims(v), 1, 10), "equi")
    @test isequal(size(g), (Inf, 10))

    # Equi should work and matrices that are wider than tall:
    g = chebfun(repeat(permutedims(v), 1, 11), "equi")
    @test isequal(size(g), (Inf, 11))

    # Equi should make lines:
    g = chebfun([-1, 0, 1], "equi")
    @test norm(g - chebfun("x")) < 10 * vscale(g) * eps()

    # Equi should make lines:
    g = chebfun([-3, -1, 1, 3], "equi")
    @test norm(g - chebfun("3*x")) < 10 * vscale(g) * eps()

    # Equi should make lines:
    g = chebfun([-1e5, 1e5], "equi")
    @test norm(g - chebfun("1e5*x")) < 10 * vscale(g) * eps()

    # Equi should make parabolas:
    g = chebfun([0, 1, 0], "equi")
    @test norm(g - chebfun("1 - x.^2")) < 10 * vscale(g) * eps()

    # Equi should also work for non-quasimatrix constant valued functions:
    u = xx[end]
    g = chebfun(u, "equi")
    @test norm(g - u) < 10 * vscale(g) * eps()

    # Equi should throw an error when trying to use it in an adaptive way:
    err = try
        chebfun("exp(x)", "equi")
        nothing
    catch ME
        ME
    end
    @test err isa ChebfunError && err.identifier == "CHEBFUN:CHEBFUN:parseInputs:equi"
end
