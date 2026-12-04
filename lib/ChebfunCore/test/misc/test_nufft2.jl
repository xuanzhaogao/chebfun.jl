# Port of tests/misc/test_nufft2.m
using ChebfunCore, Test, LinearAlgebra, Random

@testset "misc/nufft2" begin
    Random.seed!(0)
    M = 100
    N = 103
    m = 105
    n = 101
    C = rand(m, n) .+ im .* rand(m, n)

    x = rand(M, N)
    y = rand(M, N)

    # Fast transform:
    F = chebfun_nufft2(C, x, y)

    # direct
    Y = zeros(ComplexF64, M, N)
    for j in 1:M
        for k in 1:N
            Y[j, k] = (transpose(exp.(-2 * pi * im * y[j, k] .* (0:m-1))) * C *
                       exp.(-2 * pi * im * x[j, k] .* (0:n-1)))
        end
    end

    @test opnorm(F - Y) / opnorm(C) < 10 * M * N * eps()
end
