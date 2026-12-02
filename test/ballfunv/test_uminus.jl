# Port of tests/ballfunv/test_uminus.m
using Chebfun, Test, LinearAlgebra
@testset "ballfunv/uminus" begin
    pref = chebfunpref()
    tol = 1e2 * pref.techPrefs.chebfuneps

    # Example 1
    F1 = ballfun((x, y, z) -> cos(y))
    F2 = ballfun((x, y, z) -> sin(x))
    F3 = ballfun((x, y, z) -> cos(y * z))
    F = ballfunv(F1, F2, F3)
    G = -F
    @test norm(F + G) < tol
end
