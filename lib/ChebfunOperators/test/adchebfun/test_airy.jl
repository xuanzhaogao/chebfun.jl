# Port of tests/adchebfun/test_airy.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test

@testset "adchebfun/airy" begin
    airy2 = f -> airy(2, f)
    funcList = [airy, airy2]
    # Call the ADCHEBFUN testUnary() method to do the tests.
    pass = adchebfun_testUnary(funcList)
    for k in axes(pass, 2), j in axes(pass, 1)
        @test pass[j, k] == 1
    end
end
