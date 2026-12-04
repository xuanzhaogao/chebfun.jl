# Port of tests/ballfun/test_coeffs2vals.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/coeffs2vals" begin
    pref = chebfunpref()
    tol = 1e2 * pref.techPrefs.chebfuneps

    # Test with function sin(r)*th*lam
    f = ballfun((x, y, z) -> sin(x) * y * z)
    exact = f.coeffs
    cfs = ChebfunCore.vals2coeffs(BallFun, ChebfunCore.coeffs2vals(BallFun, f.coeffs))
    @test norm(vec(exact) - vec(cfs), Inf) < tol

    # Example 2
    f = lam -> exp(1im * lam)
    lam = pi .* trigpts(3)
    vals = transpose(f.(lam))
    cfs = [0 0 1]
    @test norm(vec(ChebfunCore.coeffs2vals(BallFun, cfs)) - vec(vals)) < tol
end
