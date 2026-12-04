# Port of tests/ballfun/test_ballfun.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
using ChebfunCore: VecOp
@testset "ballfun/ballfun" begin
    pref = chebfunpref()
    tol = pref.techPrefs.chebfuneps

    # Example 1 :
    f = ballfun((x, y, z) -> x)
    exact = ballfun((r, lam, th) -> r * sin(th) * cos(lam), "spherical")
    @test norm(f - exact) < tol

    # Example 2 :
    f = ballfun((x, y, z) -> y)
    exact = ballfun((r, lam, th) -> r * sin(th) * sin(lam), "spherical")
    @test norm(f - exact) < tol

    # Example 3 :
    f = ballfun((x, y, z) -> z)
    exact = ballfun((r, lam, th) -> r * cos(th), "spherical")
    @test norm(f - exact) < tol

    # Example 4 :
    f = ballfun((x, y, z) -> x * z)
    exact = ballfun((r, lam, th) -> r * sin(th) * cos(lam) * r * cos(th), "spherical")
    @test norm(f - exact) < tol

    # Example 5 :
    f = ballfun((x, y, z) -> sin(x * y * z))
    exact = ballfun((r, lam, th) -> sin(r * sin(th) * cos(lam) * r * sin(th) * sin(lam) * r * cos(th)),
                    "spherical")
    @test norm(f - exact) < tol

    # Example 6 : (Test 'coeffs' flag.) with rcos(th)
    m = 10; n = 11; p = 12
    F = zeros(m, n, p)
    F[2, n÷2+1, p÷2] = 1 / 2; F[2, n÷2+1, p÷2+2] = 1 / 2
    f = ballfun(F, "coeffs")
    g = ballfun((r, lam, th) -> r * cos(th), "spherical")
    @test norm(f - g) < tol

    # Example 7 :
    f = ballfun((x, y, z) -> cos(x * y * z))
    g = ballfun((r, lam, th) -> cos(r * sin(th) * cos(lam) * r * sin(th) * sin(lam) * r * cos(th)),
                "spherical")
    @test norm(f - g) < tol

    # Example 8
    op = VecOp((x, y, z) -> cos.(x .* y .* z))
    f = ballfun(op)
    g = ballfun(op, "vectorize")
    @test norm(f - g) < tol

    # Example 9 :
    f = ballfun((x, y, z) -> x * z)
    exact = ballfun((r, lam, th) -> r * sin(th) * cos(lam) * r * cos(th), "spherical")
    @test norm(f - exact) < tol

    # Example 10 :
    f = ballfun((x, y, z) -> sin(x * y * z))
    exact = ballfun((r, lam, th) -> sin(r * sin(th) * cos(lam) * r * sin(th) * sin(lam) * r * cos(th)),
                    "spherical")
    @test norm(f - exact) < tol

    # Example 11: (MATLAB @(x,y,z)x*y, a non-vectorized handle)
    f = ballfun(VecOp((x, y, z) -> x * y), "vectorize")
    exact = ballfun(VecOp((x, y, z) -> x .* y))
    @test norm(f - exact) < tol

    # Example 12:
    f = ballfun(VecOp((x, y, z) -> x * z * y), "vectorize")
    exact = ballfun(VecOp((x, y, z) -> x .* z .* y))
    @test norm(f - exact) < tol

    # Example 13
    f = ballfun((x, y, z) -> cos(x * y), [50, 51, 52])
    exact = ballfun((x, y, z) -> cos(x * y))
    @test norm(f - exact) < tol

    # Example 14
    exact = ballfun((x, y, z) -> cos(x * y))
    f = ballfun(exact, [51, 50, 49], "vectorize")
    @test norm(f - exact) < tol

    # Example 15
    exact = ballfun((x, y, z) -> sin(x * y))
    E = coeffs3(exact, 49, 50, 51)
    f = ballfun(E, "coeffs", [51, 53, 51])
    @test norm(f - exact) < tol
end
