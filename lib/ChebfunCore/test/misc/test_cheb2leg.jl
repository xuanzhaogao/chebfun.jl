# Port of tests/misc/test_cheb2leg.m
using ChebfunCore, Test, LinearAlgebra, Random

@testset "misc/cheb2leg" begin
    # Choose a tolerance:
    tol = 5e-12

    ## Small N:

    # Test scalar conversion (c_cheb is a MATLAB row vector, so this is the
    # trivial N < 2 case):
    N = 20
    c_cheb = permutedims([zeros(N); 1.0])
    c_leg = cheb2leg(c_cheb)
    err = norm(vec(c_cheb - c_leg), Inf)
    @test err < tol

    # Test an arbitrary vector against a stored value:
    c_cheb = 1 ./ collect(N:-1:1) .^ 2
    c_cheb[2:2:end] = -c_cheb[2:2:end]
    c_leg = cheb2leg(c_cheb)
    c_leg2 = 0.011460983274163
    err = abs(c_leg[2] - c_leg2) / abs(c_leg2)
    @test err < tol

    # Test conversion back to cheb coeffs:
    c_cheb2 = leg2cheb(c_leg)
    err = norm(c_cheb2 - c_cheb, Inf)
    @test err < tol

    ## Large N:

    N = 1000
    c_cheb = permutedims([zeros(N); 1.0])
    c_leg = cheb2leg(c_cheb)
    err = norm(vec(c_cheb - c_leg), Inf)
    @test err < 10 * tol

    # Test an arbitrary vector against a stored value:
    c_cheb = 1 ./ collect(N:-1:1) .^ 2
    c_cheb[2:2:end] = -c_cheb[2:2:end]
    c_leg = cheb2leg(c_cheb)
    c_leg442 = -8.239505429144573e-04
    err = abs(c_leg[559] - c_leg442) / abs(c_leg442)
    @test err < 10 * tol

    # Test conversion back to cheb coeffs:
    c_cheb2 = leg2cheb(c_leg)
    err = norm(c_cheb2 - c_cheb, Inf)
    @test err < tol

    # Test vectorization:
    Random.seed!(0)
    A = rand(3, 10)
    E = copy(A)
    B = cheb2leg(A)
    for jj in 1:size(A, 2)
        E[:, jj] = cheb2leg(A[:, jj])
    end
    @test opnorm(B - E) < tol

    # Test vectorization:
    A = rand(514, 10)
    E = copy(A)
    B = cheb2leg(A)
    for jj in 1:size(A, 2)
        E[:, jj] = cheb2leg(A[:, jj])
    end
    @test opnorm(B - E) < tol

    # Test normalization:
    A = rand(10, 2)
    B = cheb2leg(A)
    C = cheb2leg(A, "norm")
    D = cheb2leg(A, "normalized")
    @test opnorm(Diagonal(1 ./ sqrt.(collect(0:9) .+ 1 / 2)) * B - C) < 10 * tol
    @test opnorm(C - D) < tol

    # Test normalization:
    A = rand(1000, 2)
    B = cheb2leg(A)
    C = cheb2leg(A, "norm")
    D = cheb2leg(A, "normalized")
    @test opnorm(Diagonal(1 ./ sqrt.(collect(0:999) .+ 1 / 2)) * B - C) < tol
    @test opnorm(C - D) < tol
end
