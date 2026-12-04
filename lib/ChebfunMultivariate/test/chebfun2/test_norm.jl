using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_norm.m
@testset "chebfun2/norm" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps
    ## Real-valued function:
    f = chebfun2((x, y) -> x)
    exact = sqrt(4 / 3)      # sqrt(sum2(x.^2))
    @test abs(norm(f) - exact) < tol
    exact = 1
    @test abs(norm(f, "inf") - exact) < tol
    # p-norm for even values of p should work
    exact = (4 / 5)^(1 / 4)
    @test abs(norm(f, 4) - exact) < tol
    ## Complex-valued function:
    f = chebfun2((x, y) -> im * x)
    exact = sqrt(4 / 3)      # sqrt(sum2(x.^2))
    @test abs(norm(f) - exact) < tol
    exact = 1
    @test abs(norm(f, "inf") - exact) < tol
    # p-norm for even values of p should work
    exact = (4 / 5)^(1 / 4)
    @test abs(norm(f, 4) - exact) < tol
    ## functions with rank>1
    f = chebfun2((x, y) -> exp(x * y))
    exact = 2.236768845167052
    @test abs(norm(f) - exact) < tol # default is the Frobenius norm
    @test abs(norm(f, "fro") - exact) < tol # Frobenius norm
    exact = 2.119814813637055
    @test abs(norm(f, 2) - exact) < tol # spectral (operator) norm
    exact = 2.925303491814361
    @test abs(norm(f, "nuc") - exact) < tol # Frobenius norm
end
