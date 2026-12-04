# Port of tests/deltafun/test_constructor.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using Chebfun1D: fun_constructor
using ChebfunCore: mnorm, linspace

@testset "deltafun/constructor" begin
    pref = chebfunpref()

    f = bndfun(0)

    deltaTol = pref.deltaPrefs.deltaTol
    proximityTol = pref.deltaPrefs.proximityTol

    d = deltafun()
    @test isempty(d) && d isa DeltaFun

    d = deltafun(fun_constructor(0))
    @test d isa DeltaFun && isempty(d.deltaMag) && isempty(d.deltaLoc) && iszero(d.funPart)

    d = deltafun(fun_constructor(x -> sin(x), MStruct(domain = [0, 1])))
    @test d isa DeltaFun && isempty(d.deltaMag) && isempty(d.deltaLoc) && !iszero(d.funPart)

    # (deltaLoc is stored as a Vector, the Julia form of MATLAB's 1 x N row.)
    d = deltafun(f, MStruct(deltaMag = rand(3, 3), deltaLoc = rand(1, 3)))
    @test size(d.deltaMag) == (3, 3) && d.deltaLoc isa Vector && length(d.deltaLoc) == 3

    d = deltafun(f, MStruct(deltaMag = rand(5, 5), deltaLoc = rand(5, 1)))
    @test size(d.deltaMag) == (5, 5) && d.deltaLoc isa Vector && length(d.deltaLoc) == 5

    deltas = rand(5, 5)
    locs = linspace(-0.9, 0.9, 5)
    a = randn(); b = randn()
    f = fun_constructor(x -> 20 * a * sin(10 * b * x), MStruct(domain = [-1, 1]))
    d = deltafun(f, MStruct(deltaMag = deltas, deltaLoc = locs))
    @test iszero(f - d.funPart) && mnorm(d.deltaMag - deltas, Inf) == 0 &&
          norm(vec(d.deltaLoc) - vec(locs)) == 0

    d = deltafun(f, MStruct(deltaMag = deltas, deltaLoc = locs), pref)
    @test iszero(f - d.funPart) && mnorm(d.deltaMag - deltas, Inf) == 0 &&
          norm(vec(d.deltaLoc) - vec(locs)) == 0

    data = MStruct()
    data.deltaMag = [-1 deltaTol/2 1 deltaTol/2]
    data.deltaLoc = [-1, 0, 0.5, 1]
    d = deltafun(f, data)
    @test (mnorm(d.deltaMag - [-1 1], Inf) == 0) && (mnorm(d.deltaLoc - [-1, 0.5], Inf) == 0)
end
