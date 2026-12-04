# Port of tests/adchebfun/test_trig2.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test

@testset "adchebfun/trig2" begin
    funcList = [acsch, asec, asecd, asech, asin, asind, asinh, atan]
    # Call the ADCHEBFUN testUnary() method to do the tests.
    pass = adchebfun_testUnary(funcList)
    for k in axes(pass, 2), j in axes(pass, 1)
        @test pass[j, k] == 1
    end
end
