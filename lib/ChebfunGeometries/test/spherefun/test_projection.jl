# Port of tests/spherefun/test_projection.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random, Statistics
using ChebfunCore: linspace, mnorm
using ChebfunMultivariate: _sa_meshgrid as meshgrid
@testset "spherefun/projection" begin
    # Test the projection onto BMC-I symmetry.
    tol = 100 * chebfunpref().cheb2Prefs.chebfun2eps
    Random.seed!(1)

    # Constant function:
    f = spherefun((x, y, z) -> 1 + 0 * x)
    # Add some noise to the samples so the result is not exactly BMC-I:
    U = sample(f, 16, 16) + (1 .- 2 * rand(16, 16)) * 1e-10
    g = spherefun(U)
    m = 101
    lam, th = meshgrid(linspace(-pi, pi, m))
    V = g(lam, th)
    # Constant at the poles:
    @test std(V[end, :]) <= tol
    @test std(V[(m-1)÷2+1, :]) < tol
    # BMC symmetry:
    id1 = 1:(m-1)÷2+1
    id2 = (m-1)÷2+1:m
    id3 = m:-1:(m-1)÷2+1
    @test mnorm(V[id1, id1] - V[id3, id2], Inf) < tol &&
          mnorm(V[id1, id2] - V[id3, id1], Inf) < tol

    # Non-constant function:
    f = spherefun((x, y, z) -> cos(pi * x * z) + sin(pi * x * y))
    U = sample(f, 16, 16) + (1 .- 2 * rand(16, 16)) * 1e-10
    g = spherefun(U)
    m = 101
    lam, th = meshgrid(linspace(-pi, pi, m))
    V = g(lam, th)
    @test std(V[end, :]) <= tol
    @test std(V[(m-1)÷2+1, :]) < tol
    id1 = 1:(m-1)÷2+1
    id2 = (m-1)÷2+1:m
    id3 = m:-1:(m-1)÷2+1
    @test mnorm(V[id1, id1] - V[id3, id2], Inf) < 10 * tol &&
          mnorm(V[id1, id2] - V[id3, id1], Inf) < 10 * tol

    # Swap the parity of the pieces: the projection should be zero.
    f = spherefun((x, y, z) -> cos(pi * x * z) + x * sin(pi * x * y))
    temp = f.idxPlus
    f.idxPlus = f.idxMinus
    f.idxMinus = temp
    g = projectOntoBMCI(f)
    @test norm(g, Inf) < tol
end
