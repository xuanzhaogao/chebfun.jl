using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_times.m
@testset "chebfun2/times" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps
    f = chebfun2((x, y) -> cos(x * y))
    h = chebfun2((x, y) -> 2 * cos(x * y))
    k = chebfun2((x, y) -> cos(x * y)^2)
    @test norm(f .* 2 - h) < tol
    @test norm(f * 2 - h) < tol
    @test norm(2 * f - h) < tol
    @test norm(2 .* f - h) < tol
    @test norm(f .^ 2 - k) < tol
    @test norm(f .* f - k) < tol
    D = [-1 1 -1 1; -2 2 -2 2; -1 pi 0 2*pi]
    for r in 1:size(D, 1)
        f = chebfun2((x, y) -> cos(x * y), D[r, :])
        g = chebfun2((x, y) -> x + y + x * y, D[r, :])
        FtimesG = chebfun2((x, y) -> cos(x * y) * (x + y + x * y), D[r, :])
        tolr = norm(D[r, :], Inf) * tol
        @test norm(f .* g - FtimesG) < 10 * tolr
    end
    f = chebfun2((x, y) -> cos(x * y))
    g = chebfun2((x, y) -> cos(2 * x * y))
    h = f * g
    @test norm(feval(h, 0, 0) - 2) < tol
end
