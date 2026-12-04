# Port of tests/misc/test_pde15s.m
#
# (MATLAB's doTests() -- demos with plotting, only run with two input
# arguments, not by the test suite -- are not ported.)
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "misc/pde15s" begin
    pref = chebfunpref()
    tol = 1e5 * pref.chebfuneps

    globalPref = chebfunpref()
    try
        chebfunpref_setDefaults("tech", ChebTech1)
        f = chebfun(x -> sin(pi * x), [-2.5, 3])
        bc = MStruct()
        bc.left = u -> diff(u)
        bc.right = 0
        opts = pdeset("plot", "off")
        uu = pde15s((t, x, u) -> 0.1 * diff(u, 2) + diff(u), 0:0.1:1, f, bc, opts)

        chebfunpref_setDefaults("tech", ChebTech2)
        f = chebfun(x -> sin(pi * x), [-2.5, 3])
        bc = MStruct()
        bc.left = u -> diff(u)
        bc.right = 0
        opts = pdeset("plot", "off")
        vv = pde15s((t, x, u) -> 0.1 * diff(u, 2) + diff(u), 0:0.1:1, f, bc, opts)

        @test norm(uu - vv) < tol
    finally
        chebfunpref_setDefaults(globalPref)
    end
end
