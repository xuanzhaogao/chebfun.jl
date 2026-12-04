using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_diff.m
@testset "chebfun2/diff" begin
    pref = chebfunpref()
    tol = 1e6 * pref.cheb2Prefs.chebfun2eps
    # Battery:  functions, df/dx, and df/dy
    f = [(x, y) -> x, (x, y) -> cos(x) * exp(y), (x, y) -> cos(x * y), (x, y) -> x^2 + x * y^2]
    fx = [(x, y) -> 1 + 0 * x, (x, y) -> -sin(x) * exp(y), (x, y) -> -y * sin(x * y), (x, y) -> 2 * x + y^2]
    fy = [(x, y) -> 0 * x, (x, y) -> cos(x) * exp(y), (x, y) -> -x * sin(x * y), (x, y) -> 2 * x * y]
    # Domains
    D = [-1 1 -1 1;
         -3 1 -1 2]
    # loop over the various options.
    r = 0
    for jj in 1:length(f)
        for rr in 1:size(D, 1)
            r = rr
            g = chebfun2(f[jj], D[r, :])
            gx = chebfun2(fx[jj], D[r, :])
            gy = chebfun2(fy[jj], D[r, :])
            dx = diff(g, 1, 2)
            dy = diff(g, 1, 1)
            @test norm(dx - gx) < tol
            @test norm(dy - gy) < tol
        end
    end
    # Check that different syntax for diff.
    jj = 3
    g = chebfun2(f[jj], D[r, :])
    err = norm(diff(g) - diff(g, 1, 1))
    @test err < tol
    err = norm(diff(g, 1) - diff(g, 1, 1))
    @test err < tol
    err = norm(diff(g, 2) - diff(g, 2, 1))
    @test err < 100 * tol
    err = norm(diff(g, 2, 2) - diff(diff(g, 1, 2), 1, 2))
    @test err < 10 * tol
end
