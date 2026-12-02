# Port of tests/spherefun/test_emptyObjects.m
using Chebfun, Test, LinearAlgebra, Random
@testset "spherefun/emptyObjects" begin
    # Check that operations on an empty SPHEREFUN do not crash.
    f = spherefun()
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
        Chebfun.squeeze(f)
        diff(f)
        cos(f)
        sin(f)
        sinh(f)
        f .^ f + f
        diag(f)
        Chebfun.trace(f)
        mean(f)
        minandmax2(f)
        median(f)
        Chebfun.flipud(f)
        Chebfun.flipdim(f, 1)
        true
    catch err
        @info "spherefun/emptyObjects" err
        false
    end
    @test pass
end
