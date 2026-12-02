# Port of tests/ballfunv/test_divergence.m
using Chebfun, Test, LinearAlgebra
@testset "ballfunv/divergence" begin
    pref = chebfunpref()
    tol = 1e2 * pref.techPrefs.chebfuneps

    # Example 1: (x,y,z)
    Vx = ballfun((r, lam, th) -> r * sin(th) * cos(lam), "spherical")
    Vy = ballfun((r, lam, th) -> r * sin(th) * sin(lam), "spherical")
    Vz = ballfun((r, lam, th) -> r * cos(th), "spherical")
    V = ballfunv(Vx, Vy, Vz)
    f = divergence(V)
    exact = ballfun((r, lam, th) -> 3, "spherical")
    @test norm(f - exact) < tol

    # Example 2: check divergence theorem
    # needs spherefun: spherefun_coeffs2spherefun, spherefunv (vertcat), spherefunv_unormal,
    # dot, sum2
    v = ballfunv((x, y, z) -> sin(x), (x, y, z) -> x * z, (x, y, z) -> cos(z))
    lhs = sum3(div(v))
    @test_broken (rhs = sum2(dot(v(1, :, :, "spherical"), spherefunv_unormal()));
                  abs(lhs - rhs) < tol)
end
