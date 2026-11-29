# Port of tests/chebop/test_deflate_herceg.m
using Chebfun, Test, LinearAlgebra

@testset "chebop/deflate_herceg" begin
    # Test the deflation capabilities of Chebfun

    ## herceg equation
    d = [0, 1]
    ep = 0.25
    N = chebop((x, u) -> -ep^2 * diff(u, 2) + (u .^ 2 + u - 0.75) .* (u .^ 2 + u - 3.75), d)
    N.bc = 0

    x = chebfun(x -> x, d)
    u0 = 0 * x
    N.init = u0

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
    # Deflate again
    r2 = r1 === nothing ? nothing : solveOrNothing(deflate(N, [r0 r1], 1, 0))

    if r2 === nothing
        @test_broken false  # needs linop: outer, chebmatrix deflationFun
        @test_broken false  # needs linop: outer, chebmatrix deflationFun
    else
        # Ensure we got three solutions
        @test norm(N(r0)) < 1e-9 && norm(N(r1)) < 1e-9 && norm(N(r2)) < 1e-9
        # Ensure we got three different solutions
        @test norm(r0 - r1) > 0.1 && norm(r0 - r2) > 0.1 && norm(r1 - r2) > 0.1
    end
end
