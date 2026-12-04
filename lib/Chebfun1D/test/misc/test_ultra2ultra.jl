# Port of tests/misc/test_ultra2ultra.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra

# To test, we construct a chebfun and obtain its coefficients using
# ultracoeffs for two values of lambda.  We then convert between these
# expansions using ultra2ultra and check the difference is within tolerance.
# (This test therefore assumes that ultracoeffs is behaving correctly.)
@testset "misc/ultra2ultra" begin
    tol = 100 * eps()

    ## Real-valued function
    f = chebfun(exp)
    lam1 = 0.6
    lam2 = 0.7
    c1 = ultracoeffs(f, lam1)
    c2 = ultracoeffs(f, lam2)
    @test norm(ultra2ultra(c1, lam1, lam2) - c2) < tol
    @test norm(ultra2ultra(c2, lam2, lam1) - c1) < tol

    ## Complex-valued function
    f = chebfun(x -> exp(im * x), [0, 3])
    lam1 = 0.6
    lam2 = 0.7
    c1 = ultracoeffs(f, lam1)
    c2 = ultracoeffs(f, lam2)
    @test norm(ultra2ultra(c1, lam1, lam2) - c2) < tol
    @test norm(ultra2ultra(c2, lam2, lam1) - c1) < tol
end
