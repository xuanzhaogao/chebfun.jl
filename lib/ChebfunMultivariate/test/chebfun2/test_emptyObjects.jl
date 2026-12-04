using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_emptyObjects.m
@testset "chebfun2/emptyObjects" begin
    # Check things work for empty chebfun2s.
    f = chebfun2()
    pass = true
    try
        f + f
        2 * f
        f * 2
        f .^ 2
        2 .^ f
        f .^ f
        sqrt(f)
        sum(f)
        integral2(f)
        # max(f)
        norm(f)
        squeeze(f)
        diff(f)
        cos(f)
        sin(f)
        sinh(f)
        f .^ f + f
        diag(f)
        trace(f)
        mean(f)
        minandmax2(f)
        median(f)
        flipud(f)
        flipdim(f, 1)
    catch
        pass = false
    end
    @test pass
end
