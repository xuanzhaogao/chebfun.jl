# Port of tests/ballfun/test_coeffs2vals.m
using Chebfun, Test, LinearAlgebra
@testset "ballfun/coeffs2vals" begin
    pref = chebfunpref()
    tol = 1e2 * pref.techPrefs.chebfuneps

    # Test with function sin(r)*th*lam
    f = ballfun((x, y, z) -> sin(x) * y * z)
    exact = f.coeffs
    cfs = Chebfun.vals2coeffs(BallFun, Chebfun.coeffs2vals(BallFun, f.coeffs))
    @test norm(vec(exact) - vec(cfs), Inf) < tol

    # Example 2
    f = lam -> exp(1im * lam)
    lam = pi .* trigpts(3)
    vals = transpose(f.(lam))
    cfs = [0 0 1]
    @test norm(vec(Chebfun.coeffs2vals(BallFun, cfs)) - vec(vals)) < tol
end
