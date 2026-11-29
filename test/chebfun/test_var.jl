# Port of tests/chebfun/test_var.m
using Chebfun, Test, LinearAlgebra, Statistics

@testset "chebfun/var" begin
    pref = chebfunpref()

    f = chebfun(Any[x -> exp(4 * pi * im * x), exp, exp], [-1, 0, 0.5, 1], pref)
    # needs arith: conj
    @test_broken abs(var(f) - exp(1) / 2) < 10 * vscale(f) * eps()
    # needs struct: transpose; arith: conj
    @test_broken begin
        ft = transpose(f)
        abs(var(ft) - exp(1) / 2) < 10 * vscale(ft) * eps()
    end

    f = chebfun(x -> [sin(x), cos(x), exp(x)], [-1, -0.5, 0, 0.5, 1], pref)
    varf_exact = [(1 - sin(2) / 2)/2 ((1 + sin(1) * cos(1)) / 2 - sin(1)^2) (1 - exp(-2))/2]
    # needs arith: minus(::ChebFun, row), conj; struct: scalar vscale
    @test_broken norm(var(f) - varf_exact, Inf) < 10 * vscale(f) * eps()
end
