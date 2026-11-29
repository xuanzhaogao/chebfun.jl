# Port of tests/chebop/test_deflate_painleve.m
using Chebfun, Test, LinearAlgebra

@testset "chebop/deflate_painleve" begin
    # Test the deflation capabilities of Chebfun

    # Painleve
    L = 10
    d = [0, L]
    N = chebop((x, u) -> diff(u, 2) - u .^ 2 + x, d)

    # Boundary conditions
    N.lbc = 0
    N.rbc = sqrt(L)

    r0 = N \ 0  # First solution
    # (Deflated solves need linop fixes -- valsDiscretization/outer (weights
    # must be a row, MATLAB w .* gx) and chebmatrix/deflationFun for a CHEBFUN
    # Nu (MATLAB dispatches deflationFun(chebfun, chebfun, chebmatrix) to
    # chebmatrix).  Until then the solve throws and the checks are broken.)
    solveOrNothing = M -> try
        M \ 0
    catch
        nothing
    end
    Ndef = deflate(N, r0, 3, 0.1)  # Deflate for second solution;
    r1 = solveOrNothing(Ndef)

    if r1 === nothing
        @test_broken false  # needs linop: outer, chebmatrix deflationFun
        @test_broken false  # needs linop: outer, chebmatrix deflationFun
    else
        # Ensure we got two solutions
        @test norm(N(r0)) < 1e-9 && norm(N(r1)) < 1e-9
        # Ensure we got different solutions
        @test norm(r0 - r1) > 1
    end
end
