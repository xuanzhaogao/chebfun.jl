# Port of tests/adchebfun/test_cumprodProd.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test

@testset "adchebfun/cumprodProd" begin
    funcList = [cumprod, prod]
    # Call the ADCHEBFUN testUnary() method to do the tests.
    pass = adchebfun_testUnary(funcList)
    for k in axes(pass, 2), j in axes(pass, 1)
        @test pass[j, k] == 1
    end
end
