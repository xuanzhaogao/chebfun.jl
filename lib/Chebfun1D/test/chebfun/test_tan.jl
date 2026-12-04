# Port of tests/chebfun/test_tan.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions

@testset "chebfun/tan" begin
    pref = chebfunpref()

    # Bug from #568.  (MATLAB: chebfun('tan(x)', pi*((-5/2):(5/2)), pref, ...).)
    f = chebfun(x -> tan(x), pi .* collect(-2.5:1.0:2.5), pref, "exps", -ones(6))
    @test length(f) < 2^16
end
