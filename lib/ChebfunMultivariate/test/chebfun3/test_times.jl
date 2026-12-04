# Port of tests/chebfun3/test_times.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/times" begin
    pref = chebfunpref()
    tol = 1e4 * pref.cheb3Prefs.chebfun3eps

    f = chebfun3((x, y, z) -> cos(x * y * z))
    h = chebfun3((x, y, z) -> 2 * cos(x * y * z))
    k = chebfun3((x, y, z) -> cos(x * y * z)^2)
    @test norm(f .* 2 - h) < tol
    @test norm(f * 2 - h) < tol
    @test norm(2 * f - h) < tol
    @test norm(2 .* f - h) < tol
    @test norm(f .^ 2 - k) < tol
    @test norm(f .* f - k) < tol

    ff = (x, y, z) -> cos(x * y * z)
    gg = (x, y, z) -> x + y + z + x * y * z
    for dom in ([-1, 1, -1, 1, -1, 1], [-2, 2, -2, 2, -2, 2], [0, pi, 0, pi, -pi / 2, pi / 2])
        f = chebfun3(ff, dom)
        g = chebfun3(gg, dom)
        FtimesG = chebfun3((x, y, z) -> ff(x, y, z) * gg(x, y, z), dom)
        tolj = norm(dom, Inf) * tol
        @test norm(f .* g - FtimesG) < tolj
    end
end
