# Port of tests/chebfun3/test_plus.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/plus" begin
    pref = chebfunpref()
    tol = 1e5 * pref.cheb3Prefs.chebfun3eps
    dom = [-1 1 -1 1 -1 1; -2 2 -2 2 -2 2; -1 pi 0 2pi -pi pi]
    ff = (x, y, z) -> cos(x * y * z)
    gg = (x, y, z) -> x + y + z + x * y * z
    for k in 1:size(dom, 1)
        f = chebfun3(ff, dom[k, :])
        g = chebfun3(gg, dom[k, :])
        FplusG = chebfun3((x, y, z) -> ff(x, y, z) + gg(x, y, z), dom[k, :])
        tolk = norm(dom[k, :], Inf) * tol
        @test norm(f + g - FplusG) < tolk
    end

    # Check that compression works.
    f = chebfun3((x, y, z) -> x)
    g = f + f
    @test rank(g) == rank(f)

    f = chebfun3((x, y, z) -> cos(x * y * z))
    g = f + f
    @test rank(g) <= rank(f)

    # Check for very small functions.
    f = chebfun3((x, y, z) -> 1e-10 * x)
    g = f + f
    @test rank(g) == rank(f)
    @test abs(vscale(g) - 2e-10) < tol

    # Check for very large functions.
    f = chebfun3((x, y, z) -> 1e100 * x)
    g = f + f
    @test rank(g) == rank(f)
    @test abs(vscale(g) - 2e100) / 2e100 < 2e-2

    # Check that adding chebfun3 with different techs works:
    ff = (x, y, z) -> sin(pi * x) * cos(pi * (x + y))
    f = chebfun3(ff)
    g = chebfun3(ff, "trig")
    fmg = f - g
    @test norm(fmg) < tol
end
