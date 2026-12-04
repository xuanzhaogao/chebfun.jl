# Port of tests/chebfun/test_subspace.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra

@testset "chebfun/subspace" begin
    pref = chebfunpref()

    # Orthonormal array-valued chebfun:
    A = chebfun(t -> [1 / sqrt(2) + 0 * t, cos(t), sin(2 * t), sin(3 * t)] ./ sqrt(pi),
                [0, 1, 2 * pi], pref)

    f = chebfun(t -> sin(10 * t) / sqrt(pi), [0, 2, 2 * pi], pref)
    alpha = [1e-10, pi / 5, pi / 2 - 1e-10]

    for k in 1:length(alpha)
        B = cos(alpha[k]) * A[:, k] + sin(alpha[k]) * f
        angle = subspace(A, B)
        pass = abs(angle - alpha[k]) < 1e3 * eps()
        angle = subspace(B, A)
        pass = pass && (abs(angle - alpha[k]) < 1e3 * eps())
        @test pass
    end

    # Check subspaces with multiple columns.
    @test abs(subspace(A[:, 1:2], A[:, 3:4]) - pi / 2) < 10 * vscale(A) * eps()
    @test abs(subspace(A[:, 1:3], A[:, 4]) - pi / 2) < 10 * vscale(A) * eps()

    # Check operation for row chebfuns.
    At = transpose(A)
    @test abs(subspace(At[1:2, :], At[3:4, :]) - pi / 2) < 10 * vscale(At) * eps()
end
