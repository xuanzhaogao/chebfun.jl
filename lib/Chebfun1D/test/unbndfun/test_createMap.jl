# Port of tests/unbndfun/test_createMap.m
using ChebfunCore, Chebfun1D, Test
using Chebfun1D: createMap

@testset "unbndfun/createMap" begin
    tol = 1e1 * eps()

    # Doubly-unbounded domain:
    dom = [-Inf, Inf]
    map = createMap(UnbndFun, dom)

    @test all(map.For([-1, 1]) .== [-Inf, Inf]) &&
          all(map.Inv([-1e100, 1e100]) .- [-1, 1] .< tol)

    # Singly-unbounded domain (left):
    dom = [-Inf, 3]
    map = createMap(UnbndFun, dom)
    @test all(map.For([-1, 1]) .== [-Inf, 3]) && all(map.Inv([-1e100, 3]) .== [-1, 1])

    # Singly-unbounded domain (right):
    dom = [-100, Inf]
    map = createMap(UnbndFun, dom)
    @test all(map.For([-1, 1]) .== [-100, Inf]) && all(map.Inv([-100, 1e100]) .== [-1, 1])
end
