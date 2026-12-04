# Port of tests/chebfun3/test_diffy.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/diffy" begin
    pref = chebfunpref()
    tol = 1e6 * pref.cheb3Prefs.chebfun3eps

    ff = Any[(x, y, z) -> x, (x, y, z) -> cos(x) * exp(y) * sin(z), (x, y, z) -> cos(x * y * z),
             (x, y, z) -> x^2 + x * y^2 * z^3]
    ffy = Any[(x, y, z) -> 0 * x, (x, y, z) -> cos(x) * exp(y) * sin(z),
              (x, y, z) -> -x * z * sin(x * y * z), (x, y, z) -> 2x * y * z^3]
    ffyy = Any[(x, y, z) -> 0 * x, (x, y, z) -> cos(x) * exp(y) * sin(z),
               (x, y, z) -> -x^2 * z^2 * cos(x * y * z), (x, y, z) -> 2x * z^3]
    dom = [-1 1 -1 1 -1 1;
           -3 1 -1 2 3 5]
    for jj in eachindex(ff)
        for r in 1:size(dom, 1)
            f = chebfun3(ff[jj], dom[r, :])
            fy = chebfun3(ffy[jj], dom[r, :])
            fyy = chebfun3(ffyy[jj], dom[r, :])
            dy = diffy(f, 1)
            dy2 = diffy(f, 2)
            @test norm(dy - fy) < tol
            @test norm(dy2 - fyy) < tol
        end
    end
end
