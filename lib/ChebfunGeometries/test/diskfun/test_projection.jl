# Port of tests/diskfun/test_projection.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random, Statistics
using ChebfunMultivariate: _sa_meshgrid as meshgrid
using ChebfunCore: linspace
@testset "diskfun/projection" begin
    tol = 100 * chebfunpref().cheb2Prefs.chebfun2eps
    Random.seed!(1)
    # Test a constant plus noise
    f = diskfun((x, y) -> 1 + 0 * x)
    # Add noise to the samples then construct a diskfun from the samples
    U = sample(f, 16, 17) + (1 .- 2 .* rand(17, 16)) .* 1e-10
    g = diskfun(U)
    # Sample the diskfun.
    m = 101
    t, r = meshgrid(linspace(-pi, pi, m), chebpts(m))
    V = g(t, r, "polar")
    # Check that it is constant along the pole
    @test std(V[div(m - 1, 2)+1, :]) < tol
    # Check that it has BMC symmetry
    id1 = 1:div(m - 1, 2)+1
    id2 = div(m - 1, 2)+1:m
    id3 = m:-1:div(m - 1, 2)+1
    @test opnorm(V[id1, id1] - V[id3, id2], Inf) < tol &&
          opnorm(V[id1, id2] - V[id3, id1], Inf) < tol
    # Test a more complicated function plus noise
    f = diskfun((x, y) -> cos(pi * x * y) + sin(3 * pi * x))
    U = sample(f, 16, 17) + (1 .- 2 .* rand(17, 16)) .* 1e-10
    g = diskfun(U)
    m = 101
    t, r = meshgrid(linspace(-pi, pi, m), chebpts(m))
    V = g(t, r, "polar")
    # Check that it is constant along the poles
    @test std(V[div(m - 1, 2)+1, :]) < tol
    # Check that it has BMC symmetry
    @test opnorm(V[id1, id1] - V[id3, id2], Inf) < 10 * tol &&
          opnorm(V[id1, id2] - V[id3, id1], Inf) < 10 * tol
    # Diskfun with a mix of even/pi-period and odd/pi-anti-periodic parts
    f = diskfun((x, y) -> cos(pi * x * y) + x * sin(pi * x * y))
    # Switch the even and odd parts.
    temp = f.idxPlus
    f.idxPlus = f.idxMinus
    f.idxMinus = temp
    # The result after projecting f should be exactly zero.
    g = projectOntoBMCII(f)
    @test norm(g, Inf) < tol
end
