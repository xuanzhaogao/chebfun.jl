# Port of tests/chebfun3/test_hosvd.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra
using ChebfunCore: mnorm

@testset "chebfun3/hosvd" begin
    pref = chebfunpref()
    tol = 10 * pref.cheb3Prefs.chebfun3eps

    f = chebfun3((x, y, z) -> x * z + x^2 * y, [0, 1, 0, 1, 0, 1])
    sv = hosvd(f)
    exactsv1 = [sqrt((109 / 720) + (sqrt(46) / 45)), sqrt((109 / 720) - (sqrt(46) / 45))]
    exactsv2 = [sqrt((109 / 720) + (sqrt(2899) / 360)), sqrt((109 / 720) - (sqrt(2899) / 360))]
    exactsv3 = exactsv2
    @test norm(sv[1] - exactsv1) < tol
    @test norm(sv[2] - exactsv2) < tol
    @test norm(sv[3] - exactsv3) < tol

    f = chebfun3((x, y, z) -> x * z + x^2 * y)
    sv, g = hosvd(f; nargout = 2)
    @test mnorm(dropdims(g.core[1:1, :, :] .* g.core[2:2, :, :]; dims = 1)) < tol
    @test mnorm(dropdims(g.core[:, 1:1, :] .* g.core[:, 2:2, :]; dims = 2)) < tol
    @test mnorm(g.core[:, :, 1] .* g.core[:, :, 2]) < tol

    sv, Score, Scols, Srows, Stubes = hosvd(f; nargout = 5)
    @test mnorm(dropdims(Score[1:1, :, :] .* Score[2:2, :, :]; dims = 1)) < tol
    @test mnorm(dropdims(Score[:, 1:1, :] .* Score[:, 2:2, :]; dims = 2)) < tol
    @test mnorm(Score[:, :, 1] .* Score[:, :, 2]) < tol
end
