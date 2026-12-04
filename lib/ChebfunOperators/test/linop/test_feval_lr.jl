# Port of tests/linop/test_feval_lr.m
# Check that left/right evaluation with linops behaves as expected.
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "linop/feval_lr" begin
    # A tolerance to check to
    tol = 1e-12

    d = [-1, 0, 1]
    x = chebfun(x -> x, d)
    s = cos(x + pi / 4) .* sign(x) + 0.5

    #%
    # Create the linops
    L = functionalBlock_feval(0, d)
    Ll = functionalBlock_feval(0, d, "left")
    Lr = functionalBlock_feval(0, d, "right")

    #%
    # True left and right points, and an averaged centre point.
    cl = -cos(pi / 4) + 0.5
    cr = cos(pi / 4) + 0.5
    c = (cl + cr) / 2

    err = zeros(5)
    #%
    # Check the forward operators
    err[1] = abs(L * s - c)
    err[2] = abs(Ll * s - cl)
    err[3] = abs(Lr * s - cr)

    #%
    # Check when discretized.
    Bl = chebmatrix(Ll)
    Br = chebmatrix(Lr)
    Bl.domain = s.domain  # must add breakpoint
    Br.domain = s.domain
    Bs = chebmatrix(s)

    #%
    # Check composition with the derivatives
    s = cos(x + pi / 4) .* abs(x) + 0.5
    D = operatorBlock_diff(s.domain)
    Al = Ll * D
    Ar = Lr * D
    cpl = -sqrt(2) / 2
    cpr = sqrt(2) / 2
    err[4] = abs(Al * s - cpl)
    err[5] = abs(Ar * s - cpr)

    #%
    @test all(err .< tol)
end
