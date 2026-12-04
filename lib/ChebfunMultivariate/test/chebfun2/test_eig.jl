using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_eig.m
@testset "chebfun2/eig" begin
    pref = chebfunpref()
    tol = 1e4 * pref.cheb2Prefs.chebfun2eps
    # Decomposition on a square domain.
    # (cheb.gallery2('challenge'), function from SIAM 100-digit challenge:)
    fa = (x, y) -> exp(sin(50x)) + sin(60exp(y)) + sin(70sin(x)) + sin(sin(80y)) -
                   sin(10(x + y)) + (x^2 + y^2) / 4
    f = chebfun2(fa)
    V, D = eig(f; nargout = 2)
    # Is it correct?
    @test norm(f * V - V * D) < tol
    # The following should give an error message as the domain is not square.
    f = chebfun2((x, y) -> x + y, [-1, 1, -2, 2])
    try
        d = eig(f)
        @test false
    catch ME
        @test ME isa ChebfunError && ME.identifier == "CHEBFUN:CHEBFUN2:eig:domainerr"
    end
end
