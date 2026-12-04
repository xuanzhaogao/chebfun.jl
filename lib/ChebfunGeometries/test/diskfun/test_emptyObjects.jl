# Port of tests/diskfun/test_emptyObjects.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "diskfun/emptyObjects" begin
    # Check things work for empty diskfuns.
    f = diskfun()
    pass = try
        f + f
        2 * f
        f * 2
        f .^ 2
        2 .^ f
        f .^ f
        sqrt(f)
        sum(f)
        integral2(f)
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
        true
    catch
        false
    end
    @test pass
end
