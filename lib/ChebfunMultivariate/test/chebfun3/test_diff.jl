# Port of tests/chebfun3/test_diff.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/diff" begin
    pref = chebfunpref()
    tol = 1e6 * pref.cheb3Prefs.chebfun3eps

    # Battery: Functions, df/dx, df/dy and df/dz.
    ff = Any[(x, y, z) -> x, (x, y, z) -> cos(x) * exp(y) * sin(z), (x, y, z) -> cos(x * y * z),
             (x, y, z) -> x^2 + x * y^2 * z^3]
    ffx = Any[(x, y, z) -> 1 + 0 * x, (x, y, z) -> -sin(x) * exp(y) * sin(z),
              (x, y, z) -> -y * z * sin(x * y * z), (x, y, z) -> 2x + y^2 * z^3]
    ffy = Any[(x, y, z) -> 0 * x, (x, y, z) -> cos(x) * exp(y) * sin(z),
              (x, y, z) -> -x * z * sin(x * y * z), (x, y, z) -> 2x * y * z^3]
    ffz = Any[(x, y, z) -> 0 * x, (x, y, z) -> cos(x) * exp(y) * cos(z),
              (x, y, z) -> -x * y * sin(x * y * z), (x, y, z) -> 3x * y^2 * z^2]

    # Domains:
    dom = [-1 1 -1 1 -1 1;
           -3 1 -1 2 3 5]

    # loop over the various options.
    r = 0
    for jj in eachindex(ff)
        for r in 1:size(dom, 1)
            f = chebfun3(ff[jj], dom[r, :])
            fx = chebfun3(ffx[jj], dom[r, :])
            fy = chebfun3(ffy[jj], dom[r, :])
            fz = chebfun3(ffz[jj], dom[r, :])
            dx = diff(f, 1, 1)
            dy = diff(f, 1, 2)
            dz = diff(f, 1, 3)
            @test norm(dx - fx) < tol
            @test norm(dy - fy) < tol
            @test norm(dz - fz) < tol
        end
    end

    # Check different syntax for diff.
    jj = 3
    r = size(dom, 1)
    f = chebfun3(ff[jj], dom[r, :])
    @test norm(diff(f) - diff(f, 1, 1)) < tol
    @test norm(diff(f, 1) - diff(f, 1, 1)) < tol
    @test norm(diff(f, 2) - diff(f, 2, 1)) < 100 * tol
    @test norm(diff(f, 2, 2) - diff(diff(f, 1, 2), 1, 2)) < 10 * tol
end
