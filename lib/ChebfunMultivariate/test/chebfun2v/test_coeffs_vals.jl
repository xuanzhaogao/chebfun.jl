# Port of tests/chebfun2v/test_coeffs_vals.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunMultivariate: chebfun2_coeffs2vals

@testset "chebfun2v/coeffs_vals" begin
    # Grab some preferences
    pref = chebfunpref()
    tol = 1e3 * pref.techPrefs.chebfuneps

    # grab some coeffs
    u = randnfun2(0.3)
    v = randnfun2(0.4)
    f = [u; v]

    # test coeffs2:
    x, y = coeffs2(f)
    @test norm(chebfun2(x, "coeffs") - u, Inf) < tol
    @test norm(chebfun2(y, "coeffs") - v, Inf) < tol

    # parameters
    x, y = coeffs2(f, 50, 60)
    @test opnorm(x - coeffs2(u, 50, 60), Inf) < tol
    @test opnorm(y - coeffs2(v, 50, 60), Inf) < tol

    # test coeffs2chebfun2v:
    f2 = chebfun2v_coeffs2chebfun2v(coeffs2(u), coeffs2(v))
    @test norm(f - f2) < tol

    # test coeffs2vals:
    x, y = coeffs2(f2)
    u, v = chebfun2v_coeffs2vals(x, y)
    @test opnorm(chebfun2_coeffs2vals(x) - u, Inf) < tol
    @test opnorm(chebfun2_coeffs2vals(y) - v, Inf) < tol

    # test vals2coeffs:
    # (MATLAB stores pass(j) = norm(x - a, 'inf'), i.e. the error itself;
    # the evident intent, a small error, is checked.)
    a, b = chebfun2v_vals2coeffs(u, v)
    @test opnorm(x - a, Inf) < tol
    @test opnorm(y - b, Inf) < tol
end
