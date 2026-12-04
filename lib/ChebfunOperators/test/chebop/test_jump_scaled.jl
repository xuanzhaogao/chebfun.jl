# Port of tests/chebop/test_jump_scaled.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/jump_scaled" begin
    # Test a scaled jump. See #1694
    A = chebop((x, u) -> diff(u, 2) - u + x, [-1, 1])
    A.lbc = 0.2
    A.rbc = 0
    A.bc = (x, u) -> [u(0.1, "left") - 4 * u(0.1, "right") - 2.2;  # Scaled jump in sol
                      jump(diff(u), 0.1, 1)]                       # Continuous first derivative
    u = A \ 0
    @test abs(u(0.1, "left") - 4 * u(0.1, "right") - 2.2) < 1e-10
end
