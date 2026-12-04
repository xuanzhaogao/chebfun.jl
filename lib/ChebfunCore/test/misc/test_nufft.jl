# Port of tests/misc/test_nufft.m
using ChebfunCore, Test, LinearAlgebra, Random

function _test_nudft1(c, omega)
    f = zeros(ComplexF64, size(omega, 1))
    for j in eachindex(f)
        f[j] = transpose(exp.(-2 * pi * im * (j - 1) / size(omega, 1) .* omega)) * c
    end
    return f
end

function _test_nudft2(c, x)
    f = zeros(ComplexF64, size(x, 1))
    omega = 0:size(c, 1)-1
    for j in eachindex(f)
        f[j] = transpose(exp.(-2 * pi * im * x[j] .* omega)) * c
    end
    return f
end

function _test_nudft3(c, x, omega)
    f = zeros(ComplexF64, size(omega, 1))
    for j in eachindex(f)
        f[j] = transpose(exp.(-2 * pi * im * x[j] .* omega)) * c
    end
    return f
end

@testset "misc/nufft" begin
    # Choose a tolerance:
    tol = eps()
    Random.seed!(0)

    # Test NUFFT-I
    for N in 10 .^ (0:4)
        omega = collect(0.0:N-1)
        omega = omega .+ 1.2 .* rand(N) ./ N
        c = rand(N) .+ im .* rand(N)
        exact = _test_nudft1(c, omega)
        fast = chebfun_nufft(c, omega, 1)
        @test norm(exact - fast, Inf) < 300 * N * tol * norm(c, 1)
    end

    # Test on random inputs:
    N = 50
    omega = N .* randn(N)
    c = rand(N) .+ im .* rand(N)
    F = exp.(-2 * pi * im .* (collect(0:N-1) ./ N) * transpose(omega))
    f = chebfun_nufft(c, omega, 1)
    @test norm(f - F * c) < 300 * N * tol * norm(c, 1)

    # Test NUFFT-II:
    for N in 10 .^ (0:4)
        x = collect(range(0, 1; length = N + 1))[1:end-1]
        x = x .+ 1.2 / N
        c = rand(N) .+ im .* rand(N)
        exact = _test_nudft2(c, x)
        fast = chebfun_nufft(c, x)
        @test norm(exact - fast, Inf) < 300 * N * tol * norm(c, 1)
    end

    # Test on random inputs:
    N = 50
    x = 100 .* rand(N)
    c = rand(N) .+ im .* rand(N)
    F = exp.(-2 * pi * im .* x * transpose(0:N-1))
    f = chebfun_nufft(c, x)
    @test norm(f - F * c) < 300 * N * tol * norm(c, 1)

    # Test NUFFT-III
    for N in 10 .^ (0:4)
        omega = collect(0.0:N-1)
        omega = omega .+ 1.2 .* rand(N) ./ N
        x = collect(range(0, 1; length = N + 1))[1:end-1]
        x = x .+ 1.2 / N
        c = rand(N) .+ im .* rand(N)
        exact = _test_nudft3(c, x, omega)
        fast = chebfun_nufft(c, x, omega, 3)
        @test norm(exact - fast, Inf) < 10000 * N * tol * norm(c, 1)
    end

    # Test NUFFT-II on nonsquare inputs:
    n = 101
    m = 3
    x = collect(range(0, 1; length = m + 1))[1:end-1]
    x = x .+ 1.01 / m
    c = rand(n)
    exact = _test_nudft2(c, x)
    fast = chebfun_nufft(c, x)
    @test norm(exact - fast, Inf) < 100 * tol * norm(c, 1)
end
