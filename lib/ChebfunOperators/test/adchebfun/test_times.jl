# Port of tests/adchebfun/test_times.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test

@testset "adchebfun/times" begin
    # Tolerance for Taylor testing
    tolOrder = 1e-2
    tolDiff = 1e-14
    # The function handle we're working with:
    func = times
    # Compare values
    err, lin = adchebfun_valueTestingBinary(func)
    # Confirm that the error returned is zero
    for j in 1:5
        @test err[j] == 0
    end
    # Taylor testing
    order1, order2, nDiff2 = adchebfun_taylorTestingBinary(func)
    # Linear combinations (columns 2:5): ORDER1 close to 1 and NDIFF2 close
    # to machine epsilon.  Nonlinear (column 1): ORDER1 ~ 1, ORDER2 ~ 2.
    linearOpResults = ((ChebfunCore.mmaximum(abs.(order1[:, 2:end]); dims = 1) .- 1) .< tolOrder) .&
                      (ChebfunCore.mmaximum(abs.(nDiff2[:, 2:end]); dims = 1) .< tolDiff)
    nonlinearOpResults = (ChebfunCore.mmaximum(abs.(order1[:, 1] .- 1)) < tolOrder) &&
                         (ChebfunCore.mmaximum(abs.(order2[:, 1] .- 2)) < tolOrder)
    @test nonlinearOpResults
    for j in 1:4
        @test linearOpResults[j]
    end
    # Linearity checking
    @test vec(lin) == [0, 1, 1, 1, 1]
end
