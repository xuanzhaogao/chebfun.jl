# Port of tests/domain/test_merge.m
using ChebfunCore, Chebfun1D, Test

@testset "domain/merge" begin
    pref = chebfunpref()

    # (MATLAB static method domain.merge -> domain_merge.)
    d = domain_merge([-Inf, 1, 10, Inf], [-Inf, 1, 5, Inf])
    @test all(d .== [-Inf, 1, 5, 10, Inf])
end
