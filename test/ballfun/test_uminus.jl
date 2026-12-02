# Port of tests/ballfun/test_uminus.m
using Chebfun, Test, LinearAlgebra
@testset "ballfun/uminus" begin
    pref = chebfunpref()
    tol = 1e4 * pref.techPrefs.chebfuneps

    f = ballfun((x, y, z) -> cos(x) * z + sin(x))
    g = -f
    @test norm(f + g) < tol
end
