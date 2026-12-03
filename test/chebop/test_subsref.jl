# Port of the operator and boundary-condition calls in @chebop/subsref.m.
using Chebfun, Test

@testset "chebop/subsref" begin
    dom = [-1, 1]
    x = chebfun(t -> t, dom)
    N = chebop((x, u, v) -> u + 2 * v, dom)
    N.bc = (x, u, v) -> u(-1) + v(-1)
    args = MStruct(type = "()", subs = ([x; 2 * x],))

    @test subsref(N, args)(0.5) == 2.5
    @test subsref(N, [MStruct(type = ".", subs = :op), args])(0.5) == 2.5
    @test subsref(N, [MStruct(type = ".", subs = :bc), args]) == -3
    @test N(args.subs...)(0.5) == 2.5
    @test subsref(N, MStruct(type = ".", subs = :domain)) == dom
end
