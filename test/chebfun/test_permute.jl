# Port of tests/chebfun/test_permute.m
using Chebfun, Test, LinearAlgebra

@testset "chebfun/permute" begin
    pref = chebfunpref()

    f = chebfun(sin, pref)

    @test norm(f - permute(f, [1, 2])) == 0

    @test norm(transpose(f) - permute(f, [2, 1])) == 0

    @test_throws Exception permute(f, [1, 1])

    @test_throws Exception permute(f, [1, 3])
end
