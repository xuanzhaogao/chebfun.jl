# Port of tests/misc/test_pswf.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra

@testset "misc/pswf" begin
    P = pswf(0:9, 4)

    # Orthogonality and number of roots.
    @test ChebfunCore.mnorm(P' * P - Diagonal(2 ./ (1:2:19))) < 1e-10
    @test length(roots(P[:, end])) == 9

    # Precomputed values from WolframAlpha, with Chebfun's sign convention.
    @test abs(feval(pswf(4, pi), 0.5) - (-0.335179227182412994123178747)) < 1e-10
    @test abs(feval(pswf(0, 1), 0) - 1.053221995207094811) < 1e-10
    @test abs(feval(pswf(100, 1), 0) - 0.079588252262137702) < 1e-10
    @test abs(feval(pswf(33, 33), 0.9) - (-0.005959162025821166)) < 1e-10
    @test abs(feval(pswf(1, 20), -1) - (-0.000000509171971545)) < 1e-10

    # Sign conventions (DLMF 30.4.2).
    f = pswf(0:20, 100)
    L = legpoly(0:20)
    @test sign.(f(0.001)) == sign.(L(0.001))
end
