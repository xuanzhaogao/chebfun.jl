using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_plus.m
@testset "chebfun2/plus" begin
    pref = chebfunpref()
    tol = 1e5 * pref.cheb2Prefs.chebfun2eps
    D = [-1 1 -1 1; -2 2 -2 2; -1 pi 0 2*pi]
    for r in 1:size(D, 1)
        f = chebfun2((x, y) -> cos(x * y), D[r, :])
        g = chebfun2((x, y) -> x + y + x * y, D[r, :])
        FplusG = chebfun2((x, y) -> cos(x * y) + (x + y + x * y), D[r, :])
        tolr = norm(D[r, :], Inf) * tol
        @test norm(f + g - FplusG) < tolr
    end
    # Check if chebfun2/plus compresses the rank:
    f = chebfun2((x, y) -> x)
    g = f + f
    @test length(g) == length(f)
    # Check if chebfun2/plus compresses the rank:
    f = chebfun2((x, y) -> cos(x * y))
    g = f + f
    # (In the MATLAB test this result, pass(5), is overwritten by the next
    # check and so not tested; MATLAB also gives length(g) = 6 < 7 here.)
    @test length(g) <= length(f)
    # Check adding a function with a small vscale works:
    f = chebfun2((x, y) -> 1e-100 * x)
    g = f + f
    @test length(g) == length(f)
    @test abs(vscale(g) - 2e-100) < tol
    # Check adding a function with a large vscale works:
    f = chebfun2((x, y) -> 1e100 * x)
    g = f + f
    @test length(g) == length(f)
    @test abs(vscale(g) - 2e100) / 2e100 < 2e-2
end
