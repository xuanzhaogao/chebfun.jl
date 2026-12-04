# Port of tests/chebfun3/test_diffz.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/diffz" begin
    pref = chebfunpref()
    tol = 1e6 * pref.cheb3Prefs.chebfun3eps

    ff = Any[(x, y, z) -> x, (x, y, z) -> cos(x) * exp(y) * sin(z), (x, y, z) -> cos(x * y * z),
             (x, y, z) -> x^2 + x * y^2 * z^3]
    ffz = Any[(x, y, z) -> 0 * x, (x, y, z) -> cos(x) * exp(y) * cos(z),
              (x, y, z) -> -x * y * sin(x * y * z), (x, y, z) -> 3x * y^2 * z^2]
    ffzz = Any[(x, y, z) -> 0 * x, (x, y, z) -> -cos(x) * exp(y) * sin(z),
               (x, y, z) -> -x^2 * y^2 * cos(x * y * z), (x, y, z) -> 6x * y^2 * z]
    dom = [-1 1 -1 1 -1 1;
           -3 1 -1 2 3 5]
    for jj in eachindex(ff)
        for r in 1:size(dom, 1)
            f = chebfun3(ff[jj], dom[r, :])
            fz = chebfun3(ffz[jj], dom[r, :])
            fzz = chebfun3(ffzz[jj], dom[r, :])
            dz = diffz(f, 1)
            dz2 = diffz(f, 2)
            @test norm(dz - fz) < tol
            @test norm(dz2 - fzz) < tol
        end
    end
end
