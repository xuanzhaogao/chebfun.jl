# Port of tests/misc/test_cumsummat.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: chebcolloc1_cumsummat, chebcolloc2_cumsummat, mnorm

@testset "misc/cumsummat" begin
    tol = 1e-10

    N = 5
    Da = cumsummat(N)
    Db = chebcolloc2_cumsummat(N)
    @test mnorm(Da - Db) < tol

    N = 5
    Da = cumsummat(N, [-2, 2])
    Db = chebcolloc2_cumsummat(N) * 2
    @test mnorm(Da - Db) < tol

    N = 5
    Da = cumsummat(N, [-2, 2], "chebcolloc2")
    Db = chebcolloc2_cumsummat(N) * 2
    @test mnorm(Da - Db) < tol

    N = 5
    Da = cumsummat(N, "chebcolloc1")         # (MATLAB: @chebcolloc1)
    Db = chebcolloc1_cumsummat(N)
    @test mnorm(Da - Db) < tol

    N = 5
    Da = cumsummat(N, [-0.5, 0.5], "chebcolloc1")
    Db = chebcolloc1_cumsummat(N) / 2
    @test mnorm(Da - Db) < tol

    # (MATLAB sets cheboppref's default discretization to chebcolloc2 here;
    # cumsummat does not depend on it.)
    N = 5
    Da = cumsummat(N)
    Db = chebcolloc2_cumsummat(N)
    @test mnorm(Da - Db) < tol
end
