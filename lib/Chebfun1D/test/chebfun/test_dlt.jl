# Port of tests/chebfun/test_dlt.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random

# Legendre-Vandermonde matrix P(x) = [P_0(x) ... P_{n-1}(x)] (MATLAB uses
# P = legpoly(0:n-1); P(x)).
function _test_legvander(x, n)
    P = zeros(length(x), n)
    P[:, 1] .= 1
    n > 1 && (P[:, 2] = x)
    for k in 1:n-2
        P[:, k+2] = ((2k + 1) .* x .* P[:, k+1] .- k .* P[:, k]) ./ (k + 1)
    end
    return P
end

function _test_dlt_direct(c)
    N = size(c, 1)
    if N == 0
        return 1 .+ 0 .* c
    end
    x = legpts(N)
    v = repeat(c[1:1, :], length(x), 1) .+ transpose(c[2, :]) .* x
    Pm1 = 1 .+ 0 .* x
    P = x                      # P_0 and P_1.
    for n in 1:(N-2)           # Recurrence relation.
        Pp1 = (2 - 1 / (n + 1)) .* (P .* x) .- (1 - 1 / (n + 1)) .* Pm1
        Pm1 = P
        P = Pp1
        v = v .+ transpose(c[n+2, :]) .* P
    end
    return v
end

@testset "chebfun/dlt" begin
    seedRNG(42)

    n = 10
    x = legpts(n)
    r = rand(n) ./ (1:n)
    rr = [r r]
    tol = 100 * n * eps()
    Px = _test_legvander(x, n)

    N = 5001
    R = rand(N) ./ (1:N)
    RR = [R R]
    Tol = 100 * N * eps()

    ## Basic test (small)
    @test norm(Px * r - chebfun_dlt(r), Inf) < tol

    ## Vector test (small)
    @test ChebfunCore.mnorm(Px * rr - chebfun_dlt(rr), Inf) < tol

    ## Test direct
    @test ChebfunCore.mnorm(Px * r - _test_dlt_direct(reshape(r, :, 1)), Inf) < tol

    ## Basic test (large)
    @test ChebfunCore.mnorm(_test_dlt_direct(reshape(R, :, 1)) - reshape(chebfun_dlt(R), :, 1), Inf) < Tol

    ## Vector test (large)
    @test ChebfunCore.mnorm(_test_dlt_direct(RR) - chebfun_dlt(RR), Inf) < Tol
end
