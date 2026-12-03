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
    @test N.op(args.subs...)(0.5) == 2.5
    @test N.op(x, args.subs...)(0.5) == 2.5
    @test N.bc(args.subs...) == -3
    S = chebop((x, u) -> u, dom)
    S.lbc = u -> u + 3
    S.rbc = u -> u - 4
    @test S.lbc(chebmatrix(x))(-1) == 2
    @test S.rbc(chebmatrix(x))(1) == -3
    domainRef = MStruct(type = ".", subs = :domain)
    @test subsref(N, domainRef) == dom
    @test subsref(N, [domainRef, MStruct(type = "()", subs = (":",))]) == dom
    @test subsref(N, [domainRef, MStruct(type = "()", subs = (Colon(), 2))]) == [1]
end
