# Port of tests/misc/test_chebpolyvalm.m
using ChebfunCore, Test, LinearAlgebra, Random

@testset "misc/chebpolyvalm" begin
    pref = chebfunpref()
    seedRNG(0)
    p_cheb = rand(3) .+ rand(3) .* im
    A = rand(3, 3) .+ rand(3, 3) .* im
    # MATLAB: f = chebtech2({[], p_cheb}); p_poly = poly(f).  For degree 2,
    # c0 T0 + c1 T1 + c2 T2 = 2 c2 x^2 + c1 x + (c0 - c2):
    p_poly = [2 * p_cheb[3], p_cheb[2], p_cheb[1] - p_cheb[3]]
    # MATLAB polyvalm(p, A) = p(1) A^2 + p(2) A + p(3) I (Horner):
    hornerm(p, A) = (p[1] .* A .+ p[2] .* Matrix(I, 3, 3)) * A .+ p[3] .* Matrix(I, 3, 3)

    err = opnorm(hornerm(p_poly, A) - chebpolyvalm(reverse(p_cheb), A))
    tol = 100 * pref.chebfuneps
    @test err < tol

    err = opnorm(hornerm(transpose(p_poly), A) - chebpolyvalm(transpose(reverse(p_cheb)), A))
    tol = 100 * pref.chebfuneps
    @test err < tol

    ok = try
        chebpolyvalm(p_cheb, rand(3, 4))
        false
    catch ME
        ME isa ChebfunError && ME.identifier == "CHEBFUN:chebpolyvalm:square"
    end
    @test ok

    ok = try
        chebpolyvalm(rand(2, 3), A)
        false
    catch ME
        ME isa ChebfunError && ME.identifier == "CHEBFUN:chebpolyvalm:vector"
    end
    @test ok
end
