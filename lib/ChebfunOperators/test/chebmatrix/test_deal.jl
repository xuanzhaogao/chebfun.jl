# Port of tests/chebmatrix/test_deal.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebmatrix/deal" begin
    #% Setup.
    pref = chebfunpref()

    # Create some CHEBFUNs and OPERATORBLOCKs.
    x = chebfun(x -> x)
    f = x
    g = sin(x)
    D = operatorBlock_diff()
    LD = linop(D)

    #% Deal a square CHEBMATRIX.
    A = [D f; g' 2]

    a = deal(A; nargout = 1)
    La = linop(a)

    # Check to make sure single output works. Do so by instantiating the
    # converting the OPERATORBLOCK to a LINOP, then instantiating it on a grid.
    prefs = cheboppref()
    prefs.discretization = chebcolloc2
    @test norm(matrix(LD, 6, prefs) - matrix(La, 6, prefs)) == 0

    #% Check to make sure multiple outputs work (there is a row-major ordering).
    a, b, c, d = deal(A; nargout = 4)

    La = linop(a)
    err = norm(matrix(LD, 6, prefs) - matrix(La, 6, prefs)) + norm(f - b) + norm(g' - c) + norm(d - 2)
    @test err == 0

    #% Deal a tall CHEBMATRIX.
    B = [f; 2 * f; 3 * f; 4 * f]
    a, b, c, d = deal(B; nargout = 4)
    abcd = [a; b; c; d]
    @test norm(B - abcd) == 0

    #% Make sure the error works.
    ok = false
    try
        a, b, c, d, e = deal(A; nargout = 5)
    catch ME
        if ME isa ChebfunError && ME.identifier == "CHEBFUN:CHEBMATRIX:deal:tooManyOutputs"
            ok = true
        end
    end
    @test ok
end
