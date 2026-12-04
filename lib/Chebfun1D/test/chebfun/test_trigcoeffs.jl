# Port of tests/chebfun/test_trigcoeffs.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra

@testset "chebfun/trigcoeffs" begin
    pref = chebfunpref()

    # Test ordering of coefficients is correct
    f_test = x -> 1 + (2 + 2im) * exp(im * 2 * pi * x) + (5 + 5im) * exp(-im * 5 * pi * x)
    f = chebfun(f_test, "trig")
    c = trigcoeffs(f)
    c_exact = [(5 + 5im), 0, 0, 0, 0, 1, 0, (2 + 2im), 0, 0, 0]
    err = vec(c) - c_exact
    @test norm(err, Inf) < 1e2 * vscale(f) * eps()

    # Test sin/cos coefficient form is returned correctly.
    f_test = x -> 1 + 5 * cos(5 * pi * x) + 10 * cos(10 * pi * x) - 7 * sin(7 * pi * x) + 8 * sin(8 * pi * x)
    f = chebfun(f_test, "trig")
    a, b = trigcoeffs(f; nargout = 2)
    a_exact = [1, 0, 0, 0, 0, 5, 0, 0, 0, 0, 10]
    b_exact = [0, 0, 0, 0, 0, 0, -7, 8, 0, 0]
    err = [vec(a) - a_exact; vec(b) - b_exact]
    @test norm(err, Inf) < 1e2 * vscale(f) * eps()

    # Test on simple combination of Fourier modes on symmetric domain about
    # the origin.
    f_test = x -> 2 + 2 * cos(2 * x) + sin(x)
    dom = [-pi, pi]
    f = chebfun(f_test, dom, "trig")
    c = trigcoeffs(f)
    c_exact = [1, 0.5im, 2, -0.5im, 1]
    err = vec(c) - c_exact
    @test norm(err, Inf) < 1e2 * vscale(f) * eps()

    # Now change domains and check that the same result is given for the
    # coefficients.
    dom = [0.1, 0.1 + 2 * pi]
    f = chebfun(f_test, dom, "trig")
    c = trigcoeffs(f)
    err = vec(c) - c_exact
    @test norm(err, Inf) < 1e2 * vscale(f) * eps()

    # Check for error when input is a chebfun and not a trigfun.
    err = try
        f = chebfun(x -> exp(cos(x)), dom)
        trigcoeffs(f)
        nothing
    catch ME
        ME
    end
    @test err isa ChebfunError && err.identifier == "CHEBFUN:CHEBFUN:trigcoeffs:chebfun"
end
