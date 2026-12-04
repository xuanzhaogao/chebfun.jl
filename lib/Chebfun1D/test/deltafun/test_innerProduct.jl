# Port of tests/deltafun/test_innerProduct.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using Chebfun1D: fun_constructor
using ChebfunCore: innerProduct

@testset "deltafun/innerProduct" begin
    pref = chebfunpref()

    # Get the tolerance:
    tol = pref.deltaPrefs.deltaTol
    d = deltafun()

    f = deltafun(fun_constructor(x -> exp(x)), [])
    zf = fun_constructor(x -> 0 .* x)
    mag = rand(1, 5)
    loc = rand(1, 5)

    g = deltafun(f.funPart, MStruct(deltaMag = mag, deltaLoc = loc))

    @test isempty(innerProduct(d, d)) && isempty(innerProduct(d, g)) &&
          isempty(innerProduct(g, d))

    # (`only` turns a 1 x 1 result into a scalar.)
    @test abs(only(innerProduct(g, f)) - (sum(mag .* feval(f, loc)) + only(sum(f .* f)))) < tol

    d = deltafun(zf, MStruct(deltaMag = [0; 1], deltaLoc = 0))
    g = deltafun(f)

    @test abs(only(innerProduct(d, g)) + feval(diff(g), 0)) < tol

    @test abs(only(innerProduct(diff(d), g)) - feval(diff(diff(g)), 0)) < tol

    loc = [-0.5, 0, 0.5]
    mag = [1 2 3; -1 0 1; 0 0 1]
    d = deltafun(zf, MStruct(deltaMag = mag, deltaLoc = loc))
    ip = sum(mag[1, :] .* feval(f, loc)) - sum(mag[2, :] .* feval(diff(f), loc)) +
         sum(mag[3, :] .* feval(diff(f, 2), loc))
    @test abs(only(innerProduct(g, d)) - ip) < tol

    d = deltafun(zf, MStruct(deltaMag = 1, deltaLoc = 0))
    ip = innerProduct(d, d)
    @test isinf(ip) && ip > 0

    ip = innerProduct(d, -d)
    @test isinf(ip) && ip < 0
end
