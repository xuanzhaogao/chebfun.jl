# Port of tests/adchebfun/test_power.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test

@testset "adchebfun/power" begin
    # Tolerance for Taylor testing
    tolOrder = 1e-2
    tolDiff = 1e-14
    # The function handle we're working with:
    func = power
    # Compare values
    err, lin = adchebfun_valueTestingBinary(func)
    for j in 1:5
        @test err[j] < tolDiff
    end
    # Taylor testing
    order1, order2 = adchebfun_taylorTestingBinary(func)
    # All operations are nonlinear: ORDER1 close to 1, ORDER2 close to 2.
    res = (ChebfunCore.mmaximum(abs.(order1 .- 1); dims = 1) .< tolOrder) .&
          (ChebfunCore.mmaximum(abs.(order2 .- 2); dims = 1) .< tolOrder)
    for j in 1:5
        @test res[j]
    end
    # Linearity checking. All operations should be detected as nonlinear.
    @test all(lin .== 0)
end
