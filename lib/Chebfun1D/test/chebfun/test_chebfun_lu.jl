# Port of tests/chebfun/test_chebfun_lu.m
# Test Chebfun LU command.
using ChebfunCore, Chebfun1D, Test, LinearAlgebra

@testset "chebfun/chebfun_lu" begin
    pref = chebfunpref()

    tol = pref.chebfuneps

    # Check accuracy on [-1,1]
    x = chebfun(x -> x)
    A = [1 x x .^ 2 x .^ 3 x .^ 4 x .^ 5]
    L, U, p = lu(A)
    Lp = feval(L, p)                     # MATLAB L(p,:)

    @test opnorm(triu(U) - U) < tol
    @test norm(A - L * U) < tol
    @test norm(diag(Lp) - ones(size(L, 2))) < 10 * tol
    @test opnorm(tril(Lp) - Lp) < 10 * tol

    # Check accuracy on [-2,3]
    x = chebfun(x -> x, [-2, 3])
    A = [1 x x .^ 2 x .^ 3 x .^ 4 x .^ 5]
    L, U, p = lu(A)
    Lp = feval(L, p)

    @test opnorm(triu(U) - U) < tol
    @test norm(A - L * U) < 1e3 * tol

    @test norm(diag(Lp) - ones(size(L, 2))) < 10 * tol

    @test opnorm(tril(Lp) - Lp) < 20 * tol
end
