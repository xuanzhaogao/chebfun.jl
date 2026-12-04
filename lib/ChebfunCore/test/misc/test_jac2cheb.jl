# Port of tests/misc/test_jac2cheb.m
using ChebfunCore, Test, LinearAlgebra, Random

@testset "misc/jac2cheb" begin
    # Note: We compare a=b=.5 and a=b=.5 as these are special (easy) cases.

    Random.seed!(1234)
    n = 100
    tol = n^2 * eps()

    ## scalar
    C = rand(n)

    err = jac2cheb(C, 0.5, 0.5) - jac2cheb(C, 0.5 + eps(), 0.5)
    err = norm(vec(err), Inf)
    @test err < tol

    err = jac2cheb(C, -0.5, -0.5) - jac2cheb(C, -0.5 + eps(), -0.5)
    err = norm(vec(err), Inf)
    @test err < tol

    ## matrix
    C = rand(n, n)

    err = jac2cheb(C, 0.5, 0.5) - jac2cheb(C, 0.5 + eps(), 0.5)
    err = norm(vec(err), Inf)
    @test err < tol

    err = jac2cheb(C, -0.5, -0.5) - jac2cheb(C, -0.5 + eps(), -0.5)
    err = norm(vec(err), Inf)
    @test err < tol
end
