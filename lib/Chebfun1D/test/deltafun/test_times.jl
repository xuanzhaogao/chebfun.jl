# Port of tests/deltafun/test_times.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using Chebfun1D: fun_constructor
using ChebfunCore: mnorm

@testset "deltafun/times" begin
    pref = chebfunpref()

    # Get the tolerance:
    dTol = pref.deltaPrefs.deltaTol

    d = deltafun(bndfun(sin), MStruct(deltaMag = 1, deltaLoc = 0))
    @test isempty(deltafun() .* deltafun())
    @test isempty(deltafun() .* d) && isempty(d .* deltafun())

    f = fun_constructor(x -> exp(-x))
    g = bndfun(sin)
    df1 = deltafun(f, [])
    df2 = deltafun(g, MStruct(deltaMag = [0; 0; 0; 0; 1], deltaLoc = 0))
    s = df1 .* df2
    @test mnorm(s.deltaMag - reshape([1, 4, 6, 4, 1], :, 1), Inf) < dTol

    f = fun_constructor(x -> exp(x))
    g = bndfun(sin)
    df1 = deltafun(f, [])
    df2 = deltafun(g, MStruct(deltaMag = [0; 0; 0; 1], deltaLoc = 0))
    s = df1 .* df2
    @test mnorm(s.deltaMag - reshape([-1, 3, -3, 1], :, 1), Inf) < dTol

    a = -4
    b = 4

    f1 = fun_constructor(x -> exp(sin(x)), MStruct(domain = [a, b]))
    d1 = 0.5 * [0 1 0;
                0 1 0;
                1 0 1]
    l1 = sort(0.9 * (a .+ (b - a) / 2 * rand(3)))

    f2 = fun_constructor(x -> exp(cos(x)), MStruct(domain = [a, b]))

    df1 = deltafun(f1, MStruct(deltaMag = d1, deltaLoc = l1))
    df2 = deltafun(f2, [])

    s = df1 .* df2
    @test iszero(s.funPart - f1 .* f2)
    @test mnorm(s.deltaLoc - sort(l1), Inf) == 0

    c1 = [feval(diff(f2, 2), l1[1]);
          -2 * feval(diff(f2, 1), l1[1]);
          feval(diff(f2, 0), l1[1])]

    c2 = [feval(diff(f2, 0) - diff(f2, 1), l1[2]);
          feval(diff(f2, 0), l1[2]);
          0]

    c3 = [feval(diff(f2, 2), l1[3]);
          -2 * feval(diff(f2, 1), l1[3]);
          feval(diff(f2, 0), l1[3])]

    deltas1 = 0.5 * [c1 c2 c3]

    err = s.deltaMag - deltas1
    @test mnorm(vec(err), Inf) < dTol

    d2 = 0.8 * [1 0 1;
                0 1 0;
                0 1 0]
    l2 = 0.0010751808168034 .+ sort(0.9 * (b - a) / 2 * rand(3))
    df2 = deltafun(f2, MStruct(deltaMag = d2, deltaLoc = l2))

    s = df1 .* df2
    @test iszero(s.funPart - f1 .* f2)
    @test mnorm(s.deltaLoc - sort(union(l1, l2)), Inf) == 0

    c1 = [feval(diff(f1, 0), l2[1]);
          0;
          0]
    c2 = [feval(diff(f1, 2) - diff(f1, 1), l2[2]);
          feval(diff(f1, 0) - 2 * diff(f1, 1), l2[2]);
          feval(diff(f1, 0), l2[2])]

    c3 = [feval(diff(f1, 0), l2[3]);
          0;
          0]

    deltas2 = 0.8 * [c1 c2 c3]

    err = [deltas1 deltas2] - s.deltaMag
    @test mnorm(vec(err), Inf) < dTol
end
