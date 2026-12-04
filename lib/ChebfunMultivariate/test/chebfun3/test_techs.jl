# Port of tests/chebfun3/test_techs.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/techs" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb3Prefs.chebfun3eps

    pref.tech = ChebTech1
    ff = (x, y, z) -> cos(x * y * z)
    dom = [-1, 1, -1, 1, -1, 1]
    f = chebfun3(ff, dom, pref)
    @test f.cols.funs[1].onefun isa ChebTech1
    @test abs(feval(f, 0, 0, 0) - ff(0, 0, 0)) < tol

    pref.tech = ChebTech2
    f = chebfun3(ff, dom, pref)
    @test f.cols.funs[1].onefun isa ChebTech2
    @test abs(feval(f, 0, 0, 0) - ff(0, 0, 0)) < tol

    pref.tech = TrigTech
    ff = (x, y, z) -> cos(pi * z) * sin(pi * y) * sin(pi * x)
    f = chebfun3(ff, dom, pref)
    @test f.cols.funs[1].onefun isa TrigTech
    @test abs(feval(f, 0, 0, 0) - ff(0, 0, 0)) < 100 * tol
end
