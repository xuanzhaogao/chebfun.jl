# Port of tests/deltafun/test_restrict.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using Chebfun1D: fun_constructor
using ChebfunCore: restrict

@testset "deltafun/restrict" begin
    pref = chebfunpref()

    d = deltafun()
    @test isempty(restrict(d, [-0.5, 0.5]))

    f = bndfun(sin)
    d = deltafun(f, MStruct(deltaMag = 1, deltaLoc = 0))
    @test !(restrict(d, [-1, -0.5]) isa DeltaFun)
    @test !(restrict(d, [0.5, 1]) isa DeltaFun)
    @test anyDelta(restrict(d, [-0.5, 0.5]))

    f = fun_constructor(x -> exp(x), MStruct(domain = [-1, 1]))
    d = deltafun(f, MStruct(deltaMag = [1 1 1 1], deltaLoc = [-0.5, -0.25, 0, 1]))
    A = restrict(d, [-1, 0, 0.5, 1])
    d1 = A[1]
    d2 = A[2]
    d3 = A[3]

    @test all(d1.deltaLoc .== [-0.5, -0.25, 0])
    @test all(d2.funPart.domain .== [0, 0.5])
    @test all(d3.deltaMag .== 1)

    # make sure interior delta functions exactly at break points
    # get divided equally in each adjacent deltafun.
    f = fun_constructor(x -> exp(x), MStruct(domain = [-1, 1]))
    data = MStruct()
    data.deltaMag = [1 1 1 1 1 1 1]
    data.deltaLoc = [-1, -0.5, -0.25, 0, 0.25, 0.5, 1]
    d = deltafun(f, data)
    A = restrict(d, [-1, 0, 0.5, 1])
    d1 = A[1]
    d2 = A[2]
    d3 = A[3]

    @test all(d1.deltaLoc .== [-1, -0.5, -0.25, 0]) && all(d1.deltaMag .== [1 1 1 0.5])
    @test all(d2.deltaLoc .== [0, 0.25, 0.5]) && all(d2.deltaMag .== [0.5 1 0.5])
    @test all(d3.deltaLoc .== [0.5, 1]) && all(d3.deltaMag .== [0.5 1])
end
