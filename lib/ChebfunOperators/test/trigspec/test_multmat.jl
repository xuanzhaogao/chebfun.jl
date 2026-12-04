# Port of tests/trigspec/test_multmat.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra
using ChebfunCore: techPref, toeplitz

@testset "trigspec/multmat" begin
    pref = techPref(TrigTech)
    tol = 10 * pref.chebfuneps

    #% CHEBFUN INPUT:
    for (m, n) in ((11, 31), (11, 32), (12, 15), (12, 16))
        # INPUT: CHEBFUN OF ODD/EVEN LENGTH M.
        # OUTPUT: MATRIX OF ODD/EVEN SIZE N.
        f = chebfun(x -> sin(pi * x), m, "trig")
        C = zeros(ComplexF64, n)
        R = zeros(ComplexF64, n)
        C[2] = -1im / 2
        R[2] = 1im / 2
        Mexact = toeplitz(C, R)
        M = trigspec_multmat(n, f)
        @test opnorm(Matrix(M) - Mexact) < tol
    end
end
