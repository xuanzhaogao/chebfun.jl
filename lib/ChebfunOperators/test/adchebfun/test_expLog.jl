# Port of tests/adchebfun/test_expLog.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test

@testset "adchebfun/expLog" begin
    funcList = [exp, expm1, log, log10, log1p, log2]
    # Call the ADCHEBFUN testUnary() method to do the tests.
    pass = adchebfun_testUnary(funcList)
    for k in axes(pass, 2), j in axes(pass, 1)
        @test pass[j, k] == 1
    end
end
