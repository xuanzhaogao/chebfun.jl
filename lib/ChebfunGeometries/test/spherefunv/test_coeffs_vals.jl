# Port of tests/spherefunv/test_coeffs_vals.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
using ChebfunCore: mnorm
@testset "spherefunv/coeffs_vals" begin
    # Grab some preferences
    pref = chebfunpref()
    tol = 1e3 * pref.techPrefs.chebfuneps

    # grab some coeffs
    u = randnfunsphere(0.3)
    v = randnfunsphere(0.4)
    w = randnfunsphere(0.3)
    f = [u; v; w]

    # test coeffs2:
    x, y, z = coeffs2(f)
    @test norm(spherefun_coeffs2spherefun(x) - u, Inf) < tol
    @test norm(spherefun_coeffs2spherefun(y) - v, Inf) < tol
    @test norm(spherefun_coeffs2spherefun(z) - w, Inf) < 10 * tol

    # parameters
    x, y, z = coeffs2(f, 50, 60)
    @test mnorm(x - coeffs2(u, 50, 60), Inf) < tol
    @test mnorm(y - coeffs2(v, 50, 60), Inf) < tol
    @test mnorm(z - coeffs2(w, 50, 60), Inf) < tol

    # test coeffs2spherefunv:
    f2 = spherefunv_coeffs2spherefunv(coeffs2(u), coeffs2(v), coeffs2(w))
    @test norm(f - f2) < tol

    # test coeffs2vals:
    x, y, z = coeffs2(f2)
    u, v, w = spherefunv_coeffs2vals(x, y, z)
    @test mnorm(spherefun_coeffs2vals(x) - u, Inf) < tol
    @test mnorm(spherefun_coeffs2vals(y) - v, Inf) < tol
    # (In MATLAB this check is overwritten by the first vals2coeffs check,
    # `j = j+2`; it is kept here.)
    @test mnorm(spherefun_coeffs2vals(z) - w, Inf) < tol

    # test vals2coeffs:
    a, b, c = spherefunv_vals2coeffs(u, v, w)
    # (MATLAB stores the errors themselves in pass(j), pass(j+1), pass(j+2),
    # so that its check is err ~= 0; the evident intent, err < tol, is
    # tested.)
    @test mnorm(x - a, Inf) < tol
    @test mnorm(y - b, Inf) < tol
    @test mnorm(z - c, Inf) < tol
end
