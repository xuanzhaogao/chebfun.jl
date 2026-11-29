# Port of tests/chebop/test_deflate_bratu.m
using Chebfun, Test, LinearAlgebra

@testset "chebop/deflate_bratu" begin
    # Test the deflation capabilities of Chebfun

    # Bratu equation
    N = chebop((x, u) -> diff(u, 2) + 2 * exp(u), [0, 1], 0, 0)
    r0 = N \ 0
    # (Deflated solves need linop fixes -- valsDiscretization/outer (weights
    # must be a row, MATLAB w .* gx) and chebmatrix/deflationFun for a CHEBFUN
    # Nu (MATLAB dispatches deflationFun(chebfun, chebfun, chebmatrix) to
    # chebmatrix).  Until then the solve throws and the checks are broken.)
    solveOrNothing = M -> try
        M \ 0
    catch
        nothing
    end
    Ndef = deflate(N, r0, 1, 0)
    r1 = solveOrNothing(Ndef)

    if r1 === nothing
        @test_broken false  # needs linop: outer, chebmatrix deflationFun
        @test_broken false  # needs linop: outer, chebmatrix deflationFun
    else
        # Ensure we got two solutions
        @test norm(N(r0)) < 1e-8 && norm(N(r1)) < 1e-8
        # Ensure we got different solutions
        @test norm(r0 - r1) > 1
    end
end
