# Port of tests/chebfun3/test_cumsum3.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/cumsum3" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb3Prefs.chebfun3eps

    # Check cumsum on cube domain ([x, y, z] = cheb.xyz)
    x = chebfun3((x, y, z) -> x); y = chebfun3((x, y, z) -> y); z = chebfun3((x, y, z) -> z)
    f = x
    g = cumsum3(f)
    gExact = (y + 1) .* (z + 1) .* (x .^ 2 / 2 - 1 / 2)
    @test norm(g - gExact) < tol
end
