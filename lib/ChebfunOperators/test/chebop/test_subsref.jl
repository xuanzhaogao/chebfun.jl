# Port of the operator and boundary-condition calls in @chebop/subsref.m.
using ChebfunCore, Chebfun1D, ChebfunOperators, Test

@testset "chebop/subsref" begin
    dom = [-1, 1]
    x = chebfun(t -> t, dom)
    N = chebop((x, u, v) -> u + 2 * v, dom)
    N.bc = (x, u, v) -> u(-1) + v(-1)
    args = MStruct(type = "()", subs = ([x; 2 * x],))
    opRef = MStruct(type = ".", subs = :op)

    @test subsref(N, args)(0.5) == 2.5
    @test subsref(N, [opRef, args])(0.5) == 2.5
    @test subsref(N, [MStruct(type = ".", subs = :bc), args]) == -3
    @test N(args.subs...)(0.5) == 2.5
    @test feval(N, x, args.subs...)(0.5) == 2.5
    U = only(args.subs)
    @test N.op(U)(0.5) == 2.5
    @test N.op(x, U)(0.5) == 2.5
    @test N.bc(U) == -3
    S = chebop(u -> 2u, dom)
    op = S.op
    @test op(3) == 6
    op = subsref(S, opRef)
    @test op(3) == 6
    @test size(S(3)) == (3, 3)
    @test size(subsref(S, [opRef, MStruct(type = "()", subs = (3,))])) == (3, 3)

    S = chebop((x, u) -> u, dom)
    S.lbc = u -> u + 3
    S.rbc = u -> u - 4
    blockArg = MStruct(type = "()", subs = (chebmatrix(x),))
    @test subsref(S, [MStruct(type = ".", subs = :lbc), blockArg])(-1) == 2
    @test subsref(S, [MStruct(type = ".", subs = :rbc), blockArg])(1) == -3
    @test S.lbc(only(blockArg.subs))(-1) == 2
    @test S.rbc(only(blockArg.subs))(1) == -3
    S.init = (x, u) -> x + u
    @test S.init(only(blockArg.subs))(0.5) == 1
    domainRef = MStruct(type = ".", subs = :domain)
    @test subsref(N, domainRef) == dom
    @test subsref(N, [domainRef, MStruct(type = "()", subs = (":",))]) == dom
    @test subsref(N, [domainRef, MStruct(type = "()", subs = (Colon(), 2))]) == [1]
end
