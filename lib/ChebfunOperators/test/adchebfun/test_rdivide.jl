# Port of tests/adchebfun/test_rdivide.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test

@testset "adchebfun/rdivide" begin
    # Tolerance for Taylor testing
    tolOrder = 1e-2
    tolDiff = 1e-14
    # The function handle we're working with:
    func = rdivide
    # Compare values
    err, lin = adchebfun_valueTestingBinary(func)
    for j in 1:5
        @test err[j] < tolDiff
    end
    # Taylor testing
    order1, order2, nDiff2 = adchebfun_taylorTestingBinary(func)
    # (MATLAB: (max(abs(order1)) - 1) < tolOrder for the linear operations.)
    linearOpResults = ((ChebfunCore.mmaximum(abs.(order1); dims = 1) .- 1) .< tolOrder) .&
                      (ChebfunCore.mmaximum(abs.(nDiff2); dims = 1) .< tolDiff)
    nonlinearOpResults = (ChebfunCore.mmaximum(abs.(order1 .- 1); dims = 1) .< tolOrder) .&
                         (ChebfunCore.mmaximum(abs.(order2 .- 2); dims = 1) .< tolOrder)
    # Cherry pick the results depending on whether the operations were linear
    # or nonlinear.
    @test nonlinearOpResults[1]      # ADCHEBFUN and ADCHEBFUN
    @test linearOpResults[2]         # ADCHEBFUN and CHEBFUN
    @test nonlinearOpResults[3]      # CHEBFUN and ADCHEBFUN
    @test linearOpResults[4]         # ADCHEBFUN and SCALAR
    @test nonlinearOpResults[5]      # SCALAR and ADCHEBFUN
    # Linearity checking
    @test vec(lin) == [0, 1, 0, 1, 0]
end
