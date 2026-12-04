# Port of tests/misc/test_cheb2jac.m
using ChebfunCore, Test, LinearAlgebra, Random

@testset "misc/cheb2jac" begin
    # Note: We compare a=b=.5 and a=b=.5 as these are special (easy) cases.

    Random.seed!(1234)
    n = 100
    tol = n^2 * eps()

    ## scalar
    C = rand(n)

    err = cheb2jac(C, 0.5, 0.5) - cheb2jac(C, 0.5 + eps(), 0.5)
    err = norm(vec(err), Inf)
    @test err < tol

    err = cheb2jac(C, -0.5, -0.5) - cheb2jac(C, -0.5 + eps(), -0.5)
    err = norm(vec(err), Inf)
    @test err < tol

    ## matrix
    C = rand(n, n)

    err = cheb2jac(C, 0.5, 0.5) - cheb2jac(C, 0.5 + eps(), 0.5)
    err = norm(vec(err), Inf)
    @test err < tol

    err = cheb2jac(C, -0.5, -0.5) - cheb2jac(C, -0.5 + eps(), -0.5)
    err = norm(vec(err), Inf)
    @test err < tol

    ## matrix
    C = rand(513, 513)

    err = cheb2jac(C, 0.5, 0.5) - cheb2jac(C, 0.5 + eps(), 0.5)
    err = norm(vec(err), Inf)
    @test err < tol

    err = cheb2jac(C, -0.5, -0.5) - cheb2jac(C, -0.5 + eps(), -0.5)
    err = norm(vec(err), Inf)
    @test err < tol
end
