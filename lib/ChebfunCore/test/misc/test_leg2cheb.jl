# Port of tests/misc/test_leg2cheb.m
using ChebfunCore, Test, LinearAlgebra, Random

# L2 norm on [-1, 1] of the Chebyshev series with coefficients c.  (The MATLAB
# test uses norm(chebfun(c, 'coeffs')); the polynomial |f|^2 of degree
# 2(n-1) is integrated exactly by (2n+1)-point Clenshaw-Curtis quadrature.)
function t_leg2cheb_l2norm(c::AbstractVector)
    n = length(c)
    M = 2 * n + 1
    v = vec(ChebfunCore.coeffs2vals(ChebTech2, [c; zeros(M - n)]))
    w = ChebfunCore.quadwts(ChebTech2, M)
    return sqrt(sum(w .* abs2.(v)))
end

@testset "misc/leg2cheb" begin
    # Choose a tolerance:
    tol = 1e-13

    ## Small N:

    # Test scalar conversion (c_leg is a MATLAB row vector, so this is the
    # trivial N < 2 case):
    N = 20
    c_leg = permutedims([zeros(N); 1.0])
    c_cheb = leg2cheb(c_leg)
    err = norm(vec(c_leg - c_cheb), Inf)
    @test err < tol

    # Test an arbitrary vector against a stored value:
    c_leg = 1 ./ collect(N:-1:1) .^ 2
    c_leg[2:2:end] = -c_leg[2:2:end]
    c_cheb = leg2cheb(c_leg)
    c_cheb2 = -0.087275909551917
    err = abs(c_cheb[2] - c_cheb2) / abs(c_cheb2)
    @test err < tol

    # Test conversion back to cheb coeffs:
    c_leg2 = cheb2leg(c_cheb)
    err = norm(c_leg2 - c_leg, Inf)
    @test err < tol

    ## Large N:

    N = 1000
    c_leg = permutedims([zeros(N); 1.0])
    c_cheb = leg2cheb(c_leg)
    err = norm(vec(c_leg - c_cheb), Inf)
    @test err < 10 * tol

    # Test an arbitrary vector against a stored value:
    c_leg = 1 ./ collect(N:-1:1) .^ 2
    c_leg[2:2:end] = -c_leg[2:2:end]
    c_cheb = leg2cheb(c_leg)
    c_cheb559 = 6.37950860067600201345500683285806679e-04
    err = abs(c_cheb[559] - c_cheb559) / abs(c_cheb559)
    @test err < 10 * tol

    # Test conversion back to cheb coeffs:
    c_leg2 = cheb2leg(c_cheb)
    err = norm(c_leg2 - c_leg, Inf)
    @test err < 10 * tol

    # Test vectorization:
    A = rand(3, 10)
    E = copy(A)
    B = leg2cheb(A)
    for jj in 1:size(A, 2)
        E[:, jj] = leg2cheb(A[:, jj])
    end
    @test opnorm(B - E) < tol

    # Test vectorization:
    A = rand(514, 10)
    E = copy(A)
    B = leg2cheb(A)
    for jj in 1:size(A, 2)
        E[:, jj] = leg2cheb(A[:, jj])
    end
    @test opnorm(B - E) < tol

    ## Test normalization, small N:
    A = zeros(10)
    A[1] = 1
    B = leg2cheb(A, "norm")
    @test (t_leg2cheb_l2norm(B) - 1) < tol

    ## Test normalization, large N:
    A = zeros(1000)
    A[1] = 1
    B = leg2cheb(A, "normalize")
    @test (t_leg2cheb_l2norm(B) - 1) < tol

    ## Test normalization and inverse, small N:
    A = zeros(10)
    A[1] = 1
    B = leg2cheb(A, "norm")
    C = cheb2leg(B, "norm")
    @test norm(A - C) < tol

    ## Test normalization and inverse, large N:
    A = zeros(1000)
    A[1] = 1
    B = leg2cheb(A, "norm")
    C = cheb2leg(B, "norm")
    @test norm(A - C) < 10 * tol

    ## Test transpose small:
    N = 10
    Random.seed!(0)
    c = rand(N)
    L = leg2cheb(Matrix{Float64}(I, N, N))
    err = norm(L' * c - leg2cheb(c, "trans"), Inf)
    @test err < 10 * tol

    ## Test transpose large:
    N = 514
    Random.seed!(0)
    c = rand(N)
    L = leg2cheb(Matrix{Float64}(I, N, N))
    err = norm(L' * c - leg2cheb(c, "trans"), Inf)
    @test err < 10 * tol
end
