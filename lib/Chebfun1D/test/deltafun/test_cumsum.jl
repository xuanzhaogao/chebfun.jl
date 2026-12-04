# Port of tests/deltafun/test_cumsum.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using Chebfun1D: fun_constructor

@testset "deltafun/cumsum" begin
    pref = chebfunpref()

    tol = pref.deltaPrefs.deltaTol

    d = deltafun()
    F = cumsum(d)
    @test isempty(F)

    f = fun_constructor(x -> exp(x))
    mag = rand(5, 5)
    loc = sort(rand(5))

    d = deltafun(f, MStruct(deltaMag = mag, deltaLoc = loc))
    F = cumsum(d)
    @test F isa AbstractVector   # MATLAB: iscell(F)

    f = fun_constructor(x -> sin(pi * x))
    d = deltafun(f, MStruct(deltaMag = [-1 1], deltaLoc = [-1, 1]))
    F = cumsum(d)
    @test !(F isa DeltaFun) && abs(feval(F, -1) - -1) < tol && abs(feval(F, 1) - -1) < tol
end
