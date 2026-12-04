# Port of tests/adchebfun/test_innerProduct.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test

@testset "adchebfun/innerProduct" begin
    # Tolerance for Taylor testing
    tolOrder = 1e-2
    tolDiff = 1e-14
    # The function handle we're working with:
    func = innerProduct
    # Compare values.  The error won't be exactly zero, due to slightly
    # different mechanisms used in CHEBFUN/INNERPRODUCT() and
    # ADCHEBFUN/INNERPRODUCT() for computing the value of the inner products.
    err, lin = adchebfun_valueTestingBinary(func)
    for j in 1:5
        @test err[j] < tolDiff
    end
    # Taylor testing
    order1, order2, nDiff2 = adchebfun_taylorTestingBinary(func)
    # Linear combinations (columns 2:5): ORDER1 close to 1 and NDIFF2 close
    # to machine epsilon.  Nonlinear (column 1): ORDER1 ~ 1, ORDER2 ~ 2.
    # (MATLAB: (max(abs(order1(:, 2:end))) - 1) < tolOrder.)
    linearOpResults = ((ChebfunCore.mmaximum(abs.(order1[:, 2:end]); dims = 1) .- 1) .< tolOrder) .&
                      (ChebfunCore.mmaximum(abs.(nDiff2[:, 2:end]); dims = 1) .< tolDiff)
    nonlinearOpResults = (ChebfunCore.mmaximum(abs.(order1[:, 1] .- 1)) < tolOrder) &&
                         (ChebfunCore.mmaximum(abs.(order2[:, 1] .- 2)) < tolOrder)
    @test nonlinearOpResults
    for j in 1:4
        @test linearOpResults[j]
    end
    # Check whether we received correct linearity information.
    @test vec(lin) == [0, 1, 1, 1, 1]
end
