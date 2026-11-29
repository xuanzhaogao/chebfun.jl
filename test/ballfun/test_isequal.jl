# Port of tests/ballfun/test_isequal.m
using Chebfun, Test, LinearAlgebra
@testset "ballfun/isequal" begin
    pref = chebfunpref()

    # Test with function 1
    f = ballfun(ones(21, 20, 22))
    g = f + f - f
    @test isequal(f, g) && isequal(g, f)
end
