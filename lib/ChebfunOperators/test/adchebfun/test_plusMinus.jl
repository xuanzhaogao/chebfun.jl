# Port of tests/adchebfun/test_plusMinus.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test

@testset "adchebfun/plusMinus" begin
    # Functions to be tested
    funcList = [plus, minus]
    # Tolerance for Taylor testing
    tolOrder = 1e-2
    tolDiff = 1e-14
    for func in funcList
        # Compare values
        err, lin = adchebfun_valueTestingBinary(func)
        # Confirm that the error returned is zero
        for j in 1:5
            @test err[j] == 0
        end
        # Taylor testing
        order1, order2, nDiff2 = adchebfun_taylorTestingBinary(func)
        # The methods tested are linear: ORDER1 close to 1, NDIFF2 close to
        # machine epsilon.
        res = (ChebfunCore.mmaximum(abs.(order1 .- 1); dims = 1) .< tolOrder) .&
              (ChebfunCore.mmaximum(abs.(nDiff2); dims = 1) .< tolDiff)
        for j in 1:5
            @test res[j]
        end
        # Linearity checking. All operations should be detected as linear.
        @test all(lin .== 1)
    end
end
