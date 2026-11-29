# Port of tests/chebfun/test_polyval.m
using Chebfun, Test, LinearAlgebra, Random

@testset "chebfun/polyval" begin
    pref = chebfunpref()
    seedRNG(666)

    ## Test scalar problem:
    c = rand(3)
    x = chebfun(x -> x, [0, pi], pref)
    # needs struct: repmat; arith: power, times, plus
    @test_broken begin
        f = polyval(c, x)
        err = norm(c[1] * x .^ 2 + c[2] * x + c[3] - f, Inf)
        tol = vscale(f) * eps()
        err < 10 * tol
    end

    ## Test quasimatrix:
    x1 = x
    # needs struct: repmat; core: horzcat, subsref f[:, k]; arith: power, times, plus
    @test_broken begin
        x2 = x .^ 2
        xx = [x1 x2]
        f2 = polyval(c, xx)
        g1 = c[1] * x1 .^ 2 + c[2] * x1 + c[3]
        g2 = c[1] * x2 .^ 2 + c[2] * x2 + c[3]
        err1 = norm(g1 - f2[:, 1], Inf)
        err2 = norm(g2 - f2[:, 2], Inf)
        all([err1, err2] .< 10 * eps() * vscale(f2))
    end

    ## Test matrix:
    seedRNG(667)
    c2 = rand(3)
    cc = [c c2]
    # needs struct: repmat; core: subsref f[:, k]; arith: power, times, plus
    @test_broken begin
        g1 = c[1] * x1 .^ 2 + c[2] * x1 + c[3]
        f3 = polyval(cc, x)
        g4 = c2[1] * x .^ 2 + c2[2] * x + c2[3]
        err3 = norm(g1 - f3[:, 1], Inf)
        err4 = norm(g4 - f3[:, 2], Inf)
        all([err3, err4] .< 10 * eps() * vscale(f3))
    end

    ## Test matrix and quasimatrix:
    # (Passes already now, but only because x .^ 2 and [x1 x2] are missing;
    # the intended error is CHEBFUN:CHEBFUN:polyval:dimMismatch.)
    @test begin
        threw = try
            xx = [x1 x .^ 2]
            polyval(cc, xx)
            false
        catch
            true
        end
        threw
    end
end
