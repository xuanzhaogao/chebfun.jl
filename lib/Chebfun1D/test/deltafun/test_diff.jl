# Port of tests/deltafun/test_diff.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using Chebfun1D: fun_constructor
using ChebfunCore: mnorm

@testset "deltafun/diff" begin
    pref = chebfunpref()

    tol = pref.deltaPrefs.deltaTol

    a = -4
    b = 4
    d = deltafun()
    @test isempty(diff(d)) && isempty(diff(d, 4))
    f = bndfun(sin, MStruct(domain = [a, b]))
    d = deltafun(f, MStruct(deltaMag = 1, deltaLoc = 0))
    @test isequal(d, diff(d, 0))

    f = fun_constructor(x -> exp(x), MStruct(domain = [a, b]))
    mag = rand(4, 4)
    mag[4, 4] = 1   # make sure this is not a trivial row.
    loc = sort(rand(4))
    d = deltafun(f, MStruct(deltaMag = mag, deltaLoc = loc))
    dp4 = diff(d, 4)
    @test iszero(diff(f, 4) - dp4.funPart)
    @test mnorm(dp4.deltaLoc - loc, Inf) == 0
    A = [zeros(4, 4); mag] - dp4.deltaMag
    @test !any(!iszero, A)
end
