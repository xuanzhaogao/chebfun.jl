# Port of tests/bndfun/test_createMap.m
using ChebfunCore, Chebfun1D, Test
using Chebfun1D: createMap

@testset "bndfun/createMap" begin
    dom = [-2.0, 7.0]
    map = createMap(BndFun, dom)

    @test all(map.For([-1, 1]) .== dom) && all(map.Inv(dom) .== [-1, 1])

    @test map.Der(1) == (dom[2] - dom[1]) / 2
end
