# Port of tests/chebfun/test_dst.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random

@testset "chebfun/dst" begin
    # TODO: include more extensive tests.
    n = 15
    seedRNG(42)
    R = rand(n, n)

    tol = 50 * eps()

    for k in 1:8
        # (The MATLAB test uses type 1 for every k.)
        @test opnorm(chebfun_idst(chebfun_dst(R, 1), 1) - R) < tol
    end

    N = 15
    x = rand(N, 2)
    tol = 100 * eps()
    k0 = collect(0:N-1)

    # DST-I
    DST1 = sin.(pi / (N + 1) .* (k0 .+ 1) * transpose(k0 .+ 1))
    @test opnorm(DST1 * x - chebfun_dst(x, 1)) < tol

    # DST-II
    DST2 = sin.(pi / N .* (k0 .+ 1) * transpose(k0 .+ 1 / 2))
    @test opnorm(DST2 * x - chebfun_dst(x, 2)) < tol

    # DST-III
    DST3 = sin.(pi / N .* (k0 .+ 1 / 2) * transpose(k0 .+ 1))
    DST3[:, end] = 0.5 .* DST3[:, end]
    @test opnorm(DST3 * x - chebfun_dst(x, 3)) < tol

    # DST-IV
    DST4 = sin.(pi / N .* (k0 .+ 1 / 2) * transpose(k0 .+ 1 / 2))
    @test opnorm(DST4 * x - chebfun_dst(x, 4)) < 10 * tol

    # DST-V
    DST5 = sin.(pi / (N + 1 / 2) .* (k0 .+ 1) * transpose(k0 .+ 1))
    @test opnorm(DST5 * x - chebfun_dst(x, 5)) < 10 * tol

    # DST-VI
    DST6 = sin.(pi / (N + 1 / 2) .* (k0 .+ 1) * transpose(k0 .+ 1 / 2))
    @test opnorm(DST6 * x - chebfun_dst(x, 6)) < 10 * tol

    # DST-VII
    DST7 = sin.(pi / (N + 1 / 2) .* (k0 .+ 1 / 2) * transpose(k0 .+ 1))
    @test opnorm(DST7 * x - chebfun_dst(x, 7)) < 10 * tol

    # DST-VIII
    DST8 = sin.(pi / (N + 1 / 2) .* (k0 .+ 1 / 2) * transpose(k0 .+ 1 / 2))
    @test opnorm(DST8 * x - chebfun_dst(x, 8)) < 10 * tol

    # IDST-I .. IDST-VII
    for (j, Dj) in enumerate((DST1, DST2, DST3, DST4, DST5, DST6, DST7))
        y = Dj \ x
        @test opnorm(y - chebfun_idst(x, j)) < tol
    end
    # IDST-VIII is not implemented (pass(24) = true in MATLAB).

    # Check complex inputs
    c = rand(10) .+ im .* rand(10)
    for j in 1:8
        v1 = chebfun_dst(c, j)
        v2 = chebfun_dst(real.(c), j) .+ im .* chebfun_dst(imag.(c), j)
        @test norm(v1 - v2) < tol
    end
end
