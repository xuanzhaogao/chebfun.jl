# Port of tests/misc/test_inufft.m
using ChebfunCore, Test, LinearAlgebra, Random

@testset "misc/inufft" begin
    # Choose a tolerance:
    tol = eps()
    Random.seed!(0)

    # Test INUFFT-I
    local omega, c, x
    for N in [10 .^ (0:3); 4000]
        omega = collect(0.0:N-1)
        omega = omega .+ 0.4 .* rand(N)
        F = exp.(-2 * pi * im .* collect(0:N-1) ./ N * transpose(omega))
        c = rand(N) .+ im .* rand(N)
        exact = F \ c
        fast = chebfun_inufft(c, omega, 1)
        @test norm(exact - fast, Inf) < 300 * N * tol * norm(c, 1)
    end

    # Check the plan works.
    fast, plan = chebfun_inufft(c, omega, 1; nargout = 2)
    @test norm(fast - plan(c)) == 0

    # Test INUFFT-II:
    for N in [10 .^ (0:3); 4000]
        x = collect(range(0, 1; length = N + 1))[1:end-1]
        x = x .+ 0.2 .* rand(N) ./ N
        F = exp.(-2 * pi * im .* x * transpose(0:N-1))
        c = rand(N) .+ im .* rand(N)
        exact = F \ c
        fast = chebfun_inufft(c, x, 2)
        @test norm(exact - fast, Inf) < 300 * N * tol * norm(c, 1)
    end

    # Check the plan works.
    fast, plan = chebfun_inufft(c, x, 2; nargout = 2)
    @test norm(fast - plan(c)) == 0

    # Check two input parameters gives INUFFT-II
    N = 100
    x = collect(range(0, 1; length = N + 1))[1:end-1]
    x = x .+ 0.2 .* rand(N) ./ N
    F = exp.(-2 * pi * im .* x * transpose(0:N-1))
    c = rand(N) .+ im .* rand(N)
    exact = F \ c
    fast = chebfun_inufft(c, x)
    @test norm(exact - fast, Inf) < 300 * N * tol * norm(c, 1)
end
