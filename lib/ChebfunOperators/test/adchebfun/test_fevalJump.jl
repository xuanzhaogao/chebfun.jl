# Port of tests/adchebfun/test_fevalJump.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test

@testset "adchebfun/fevalJump" begin
    fevalFun = u -> feval(u, 0.3)
    jumpFun = u -> jump(u, 0.5, -1)
    funcList = [fevalFun, jumpFun]
    # Tolerance for Taylor testing
    tolOrder = 1e-2
    tolDiff = 1e-12
    for k in eachindex(funcList)
        # Call the valueTesting method, which also returns linearity information
        err, lin = adchebfun_valueTesting(funcList[k])
        # First, check that the computed function values match what we expect
        @test err == 0
        # Call the taylorTesting method
        order1, order2, nDiff2 = adchebfun_taylorTesting(funcList[k])
        # The methods tested are linear, so nDiff2 should be close to machine
        # epsilon.  The jump method gives exactly zero entries in nDiff2
        # (leading to NaNs in the orders).
        if k != 2
            @test (ChebfunCore.mmaximum(abs.(order1 .- 1)) < tolOrder) &&
                  (ChebfunCore.mmaximum(abs.(vec(nDiff2))) < tolDiff)
        else
            @test !any(nDiff2 .!= 0)
        end
        # Check that we received the correct linearity information
        @test all(lin .== 1)
    end
end
