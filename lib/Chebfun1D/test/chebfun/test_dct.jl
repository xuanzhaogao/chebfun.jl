# Port of tests/chebfun/test_dct.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random

@testset "chebfun/dct" begin
    # TODO: include more extensive tests.
    n = 5
    seedRNG(42)
    R = rand(n, n)

    tol = n * eps()

    for k in 1:8
        # (The MATLAB test uses type 1 for every k.)
        @test opnorm(chebfun_idct(chebfun_dct(R, 1), 1) - R) < tol
    end

    N = 13
    x = rand(N, 2)
    tol = 50 * eps()
    k0 = collect(0:N-1)

    # DCT-I
    DCT1 = cos.(pi / (N - 1) .* k0 * transpose(k0))
    DCT1[:, [1, end]] = 0.5 .* DCT1[:, [1, end]]
    @test opnorm(DCT1 * x - chebfun_dct(x, 1)) < tol

    # DCT-II
    DCT2 = cos.(pi / N .* k0 * transpose(k0 .+ 1 / 2))
    @test opnorm(DCT2 * x - chebfun_dct(x, 2)) < tol

    # DCT-III
    DCT3 = cos.(pi / N .* (k0 .+ 1 / 2) * transpose(k0))
    DCT3[:, 1] = 0.5 .* DCT3[:, 1]
    @test opnorm(DCT3 * x - chebfun_dct(x, 3)) < tol

    # DCT-IV
    DCT4 = cos.(pi / N .* (k0 .+ 1 / 2) * transpose(k0 .+ 1 / 2))
    @test opnorm(DCT4 * x - chebfun_dct(x, 4)) < 10 * tol

    # DCT-V
    DCT5 = cos.(pi .* k0 * transpose(k0) ./ (N - 1 / 2))
    @test opnorm(DCT5 * x - chebfun_dct(x, 5)) < 10 * tol

    # DCT-VI
    DCT6 = cos.(pi .* k0 * transpose(k0 .+ 1 / 2) ./ (N - 1 / 2))
    @test opnorm(DCT6 * x - chebfun_dct(x, 6)) < 10 * tol

    # DCT-VII
    DCT7 = cos.(pi .* (k0 .+ 1 / 2) * transpose(k0) ./ (N - 1 / 2))
    @test opnorm(DCT7 * x - chebfun_dct(x, 7)) < 10 * tol

    # DCT-VIII
    DCT8 = cos.(pi .* (k0 .+ 1 / 2) * transpose(k0 .+ 1 / 2) ./ (N + 1 / 2))
    @test opnorm(DCT8 * x - chebfun_dct(x, 8)) < 10 * tol

    # IDCT-I .. IDCT-VIII
    for (j, Dj) in enumerate((DCT1, DCT2, DCT3, DCT4, DCT5, DCT6, DCT7, DCT8))
        y = Dj \ x
        @test opnorm(y - chebfun_idct(x, j)) < tol
    end

    # Check complex inputs
    c = rand(10) .+ im .* rand(10)
    for j in 1:8
        v1 = chebfun_dct(c, j)
        v2 = chebfun_dct(real.(c), j) .+ im .* chebfun_dct(imag.(c), j)
        @test norm(v1 - v2) < tol
    end
end
