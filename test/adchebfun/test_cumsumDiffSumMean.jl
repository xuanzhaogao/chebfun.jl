# Port of tests/adchebfun/test_cumsumDiffSumMean.m
using Chebfun, Test, Statistics

@testset "adchebfun/cumsumDiffSumMean" begin
    funcList = [diff, u -> diff(u, 2), u -> diff(u, 4),
                sum, u -> sum(u, -0.25, 0.8),
                cumsum, u -> cumsum(u, 2),
                mean]
    # (MATLAB's list also has deriv(u, 0:0.01:0.1, 2): see below.)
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
        # We expect all elements of ORDER1 to be close to 1. Since the methods
        # being tested are all linear, ORDER2 will be noise, but nDiff2 should
        # have values close to machine epsilon.
        @test (Chebfun.mmaximum(abs.(order1 .- 1)) < tolOrder) &&
              (Chebfun.mmaximum(abs.(vec(nDiff2))) < tolDiff)
        # Check that we received the correct linearity information
        @test all(lin .== 1)
    end
    # deriv at a vector of points: the evaluation functional at a vector of
    # locations.  needs linop: functionalBlock_feval with a vector location
    # (MATLAB checks the domain with an elementwise |).
    derivFun = u -> deriv(u, collect(0:0.01:0.1), 2)
    @test_broken begin
        err, lin = adchebfun_valueTesting(derivFun)
        order1, order2, nDiff2 = adchebfun_taylorTesting(derivFun)
        (err == 0) && (Chebfun.mmaximum(abs.(order1 .- 1)) < tolOrder) &&
            (Chebfun.mmaximum(abs.(vec(nDiff2))) < tolDiff) && all(lin .== 1)
    end
end
