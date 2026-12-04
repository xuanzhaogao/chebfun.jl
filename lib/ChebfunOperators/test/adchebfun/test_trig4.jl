# Port of tests/adchebfun/test_trig4.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test

@testset "adchebfun/trig4" begin
    funcList = [csch, sec, secd, sech, sin, sinc, sind, sinh, tan, tand, tanh]
    # Call the ADCHEBFUN testUnary() method to do the tests.
    pass = adchebfun_testUnary(funcList)
    for k in axes(pass, 2), j in axes(pass, 1)
        @test pass[j, k] == 1
    end
end
