# Port of tests/adchebfun/test_bessel.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, SpecialFunctions

@testset "adchebfun/bessel" begin
    besselj1 = f -> besselj(1, f)
    besselj25 = f -> besselj(2.5, f)
    funcList = [besselj1, besselj25]
    # Call the ADCHEBFUN testUnary() method to do the tests.
    pass = adchebfun_testUnary(funcList)
    for k in axes(pass, 2), j in axes(pass, 1)
        @test pass[j, k] == 1
    end
end
