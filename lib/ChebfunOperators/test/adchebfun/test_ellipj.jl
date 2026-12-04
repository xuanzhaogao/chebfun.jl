# Port of tests/adchebfun/test_ellipj.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test

@testset "adchebfun/ellipj" begin
    # List of ellipj functions to test, with different inputs (they return
    # several outputs when called with nargout > 1)
    ellipj075 = (f; nargout = 1) -> ellipj(f, 0.75; nargout = nargout)
    ellipj1 = (f; nargout = 1) -> ellipj(f, 1; nargout = nargout)
    ellipFunctions = [ellipj075, ellipj1]
    # How many iterations we want to in the Taylor testing
    numSteps = 6
    # Tolerance for Taylor testing
    tol = 1e-2
    # Note that all three outputs of ellipj: SN, CN and DN are tested at the
    # same time in the taylorTesting method.
    for k in eachindex(ellipFunctions)
        # Call the valueTesting method, which also returns linearity information
        err, lin = adchebfun_valueTesting(ellipFunctions[k])
        # First, check that the computed function values match what we expect
        @test err == 0
        # Call the taylorTesting method
        order1, order2 = adchebfun_taylorTesting(ellipFunctions[k], numSteps, 3)
        # We expect all elements of ORDER1 to be close to 1, and of ORDER2 to
        # be close to 2.
        @test (ChebfunCore.mmaximum(abs.(order1 .- 1)) < tol) &
              (ChebfunCore.mmaximum(abs.(order2 .- 2)) < tol)
        # Check that we received the correct linearity information
        @test all(lin .== 0)
    end
end
