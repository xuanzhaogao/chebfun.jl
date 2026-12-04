# Port of tests/adchebfun/test_norm.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "adchebfun/norm" begin
    normFun1 = u -> norm(u, 2)
    normFun2 = u -> norm(u, 2) .^ 2
    normFun3 = u -> 1 ./ norm(u, 2)
    normFun4 = u -> 1 ./ norm(u, 2) .^ 2
    # (In MATLAB, normFun5 is defined twice; the second definition is used.)
    normFun5 = u -> norm(u, 2) .^ 2 .+ norm(diff(u)) .^ 3
    funcList = [normFun1, normFun2, normFun3, normFun4, normFun5]
    # Call the ADCHEBFUN testUnary() method to do the tests.
    pass = adchebfun_testUnary(funcList)
    for k in axes(pass, 2), j in axes(pass, 1)
        @test pass[j, k] == 1
    end
end
