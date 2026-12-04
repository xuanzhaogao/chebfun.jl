# Port of tests/chebfun3v/test_syntax.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3v/syntax" begin
    # Check different syntax in CHEBFUN3V constructor.
    pref = chebfunpref()
    tol = 1e5 * pref.cheb3Prefs.chebfun3eps

    dom = [-1 1 -1 1 -1 1;
           -1 1 1 2 -5 -3]

    for jj in 1:size(dom, 1)
        f = (x, y, z) -> cos(x * z) + sin(x * y)
        g = (x, y, z) -> cos(x * y * z)

        fcheb = chebfun3(f, dom[jj, :])
        gcheb = chebfun3(g, dom[jj, :])

        F1 = chebfun3v(f, g, dom[jj, :])
        F2 = chebfun3v([f; g], dom[jj, :])          # MATLAB cell array {f; g}
        F3 = chebfun3v(fcheb, gcheb)
        F4 = chebfun3v(fcheb, gcheb, dom[jj, :])

        @test norm(F1 - F2) < tol
        @test norm(F2 - F3) < tol
        @test norm(F3 - F4) < tol
    end
end
