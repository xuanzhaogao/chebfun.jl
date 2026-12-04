# Port of tests/chebfun3/test_emptyObjects.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/emptyObjects" begin
    f = chebfun3()
    ok = try
        f + f
        2 * f
        f * 2
        f .^ 2
        2 .^ f
        f .^ f
        sqrt(f)
        sum(f)
        sum2(f)
        sum3(f)
        integral(f)
        diff(f)
        sin(f)
        cos(f)
        sinh(f)
        f .^ f + f
        tucker(f)
        mean(f)
        max3(f)
        norm(f)
        minandmax3(f)
        permute(f)
        true
    catch
        false
    end
    @test ok
end
