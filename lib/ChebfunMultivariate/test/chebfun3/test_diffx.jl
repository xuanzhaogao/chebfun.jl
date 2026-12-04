# Port of tests/chebfun3/test_diffx.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/diffx" begin
    pref = chebfunpref()
    tol = 1e4 * pref.cheb3Prefs.chebfun3eps

    ff = Any[(x, y, z) -> x, (x, y, z) -> cos(x) * exp(y) * sin(z), (x, y, z) -> x^2 + x * y^2 * z^3]
    ffx = Any[(x, y, z) -> 1 + 0 * x, (x, y, z) -> -sin(x) * exp(y) * sin(z),
              (x, y, z) -> 2x + y^2 * z^3]
    ffxx = Any[(x, y, z) -> 0 * x, (x, y, z) -> -cos(x) * exp(y) * sin(z), (x, y, z) -> 2]
    dom = [-1 1 -1 1 -1 1;
           -2 0 0 2 -1 1]
    for jj in eachindex(ff)
        for r in 1:size(dom, 1)
            f = chebfun3(ff[jj], dom[r, :])
            fx = chebfun3(ffx[jj], dom[r, :])
            fxx = chebfun3(ffxx[jj], dom[r, :])
            dx = diffx(f, 1)
            dx2 = diffx(f, 2)
            @test norm(dx - fx) < tol
            @test norm(dx2 - fxx) < tol
        end
    end
end
