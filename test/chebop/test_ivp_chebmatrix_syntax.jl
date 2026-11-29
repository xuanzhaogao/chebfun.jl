# Port of tests/chebop/test_ivp_chebmatrix_syntax.m
using Chebfun, Test, LinearAlgebra

@testset "chebop/ivp_chebmatrix_syntax" begin
    # Test CHEBMATRIX syntax for IVPs, using full Brusselator IVP:
    # (MATLAB's operators use u^2*v etc., which the chebop vectorizes; written
    # dotted here.)

    ## Setup
    dom = [0, 5]
    tol = 1e-14

    ## With CHEBOP, multiple variable syntax for reference
    N = chebop((t, u, v, w) -> [
            diff(u) - 1 - u .^ 2 .* v + (w + 1) .* u;
            diff(v) - u .* w + u .^ 2 .* v;
            diff(w) - 1.5 + w .* u], dom)
    ## Test with left and right BCs:
    N.lbc = [1; 3; 4]
    uL = N \ 0
    N.lbc = nothing
    @test norm(vec(feval(uL, dom[1])) - [1; 3; 4]) < tol
    ##
    N.lbc = nothing
    N.rbc = [0.7; 0.9; 1.2]
    uR = N \ 0
    @test norm(vec(feval(uR, dom[end])) - [0.7; 0.9; 1.2]) < tol
    ## CHEBMATRIX syntax

    # Define a new CHEBOP
    M = chebop((t, u) -> [
            diff(u[1]) - 1 - u[1] .^ 2 .* u[2] + (u[3] + 1) .* u[1];
            diff(u[2]) - u[1] .* u[3] + u[1] .^ 2 .* u[2];
            diff(u[3]) - 1.5 + u[3] .* u[1]], dom)

    ## CHEBMATRIX left boundary conditions
    M.lbc = u -> [u[1] - 1; u[2] - 3; u[3] - 4]
    vL1 = M \ 0
    # Results should be identical to above
    @test norm(vL1 - uL) == 0

    ## Vector LBC
    M.lbc = [1; 3; 4]
    vL2 = M \ 0
    @test norm(vL2 - uL) == 0

    ## CHEBMATRIX right boundary conditions
    M.lbc = nothing
    M.rbc = u -> [u[1] - 0.7; u[2] - 0.9; u[3] - 1.2]
    vR1 = M \ 0
    # Results should be identical to above
    @test norm(vR1 - uR) == 0

    ## Vector RBC
    M.rbc = [0.7; 0.9; 1.2]
    vR2 = M \ 0
    @test norm(vR2 - uR) == 0
end
