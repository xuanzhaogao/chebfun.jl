# Port of tests/adchebfun/test_volt.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test

@testset "adchebfun/volt" begin
    K = (s, t) -> exp(-(s - t)^2)
    func = u -> volt(K, u)
    # Tolerance for Taylor testing
    tolOrder = 1e-2
    tolDiff = 1e-12
    # Call the valueTesting method, which also returns linearity information
    err, lin = adchebfun_valueTesting(func)
    # First, check that the computed function values match what we expect
    @test err == 0
    # Call the taylorTesting method
    order1, order2, nDiff2 = adchebfun_taylorTesting(func, 2)
    # VOLT is linear: nDiff2 should have values close to machine epsilon.
    @test (ChebfunCore.mmaximum(abs.(order1 .- 1)) < tolOrder) &&
          (ChebfunCore.mmaximum(abs.(vec(nDiff2))) < tolDiff)
    # Check that we received the correct linearity information
    @test all(lin .== 1)
end
