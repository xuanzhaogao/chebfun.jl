# Port of tests/fun/test_detectEdge.m
# We test detectEdge directly by giving it function handles with known
# discontinuities in the 0, ..., 4th derivatives.
using Chebfun, Test, LinearAlgebra, Random
using Chebfun: MStruct, classicfun_constructor, fun_detectEdge

@testset "fun/detectEdge" begin
    pref = chebfunpref()

    # Number of points to test:
    M = 10
    # Random points in [0, 1]: the values of MATLAB's seedRNG(13); rand(10,1)
    # (the success of this test depends on the points, so they are fixed).
    x0 = reinterpret.(Float64, [0x3fe8e2f02a6deae2, 0x3fce67c02dc03de0, 0x3fea607d5f926a0d,
                                0x3feee76adcb77402, 0x3fef1f8c5f08ca3e, 0x3fdd054ffe03671c,
                                0x3fe37d469e6deb69, 0x3fe8d11cfb2d13ee, 0x3fe48818b58d5b23,
                                0x3fe71ac5f95c83f9])

    # Initialise edge vector:
    edge = zeros(M)

    f = classicfun_constructor(0, MStruct(domain = [0.0, 1.0]))

    # Jump:
    for j in 1:M
        edge[j] = fun_detectEdge(f, x -> exp(x) + cos(7 * x) + 0.1 * sign(x - x0[j]), 1, 1, pref)
    end
    err = norm(edge - x0, Inf)
    @test err < 5e-14

    # C1:
    for j in 1:M
        edge[j] = fun_detectEdge(f, x -> exp(x) + cos(7 * x) + 0.1 * abs(x - x0[j]), 1, 1, pref)
    end
    err = norm(edge - x0, Inf)
    # BROKEN (outside classicfun): for x0[4] the search reaches the rounding
    # noise of op, where Julia's exp/cos differ from MATLAB's by 1 ulp (e.g.
    # op(0x3feee76adcb77423) = 3.5151040201043275 in Julia, ...267 in
    # MATLAB); findJump then rejects the edge and bisects (edge = 0.5).  The
    # iterates agree with MATLAB until that point.
    @test_broken err < 5e-14

    # C2:
    for j in 1:M
        edge[j] = fun_detectEdge(f, x -> sign(x - x0[j]) * (x - x0[j]), 1, 1, pref)
    end
    err = norm(edge - x0, Inf)
    @test err < 5e-14

    # C3:
    for j in 1:M
        edge[j] = fun_detectEdge(f, x -> abs(x - x0[j])^3, 1, 1, pref)
    end
    err = norm(edge - x0, Inf)
    @test err < 5e-14

    # C4:
    for j in 1:M
        edge[j] = fun_detectEdge(f, x -> sign(x - x0[j]) * (x - x0[j])^3, 1, 1, pref)
    end
    err = norm(edge - x0, Inf)
    @test err < 5e-14

    ## Two examples from #809:
    f = classicfun_constructor(0, MStruct(domain = [0.0, 1.0]))
    x0 = reinterpret(Float64, 0x3fe55ec001aabd80)  # 0.667816165214319
    op = x -> exp(x) + cos(7 * x) + 0.1 * sign(x - x0)
    edge = fun_detectEdge(f, op, 1, 1, pref)
    err = abs(edge - x0)
    @test err < 5 * eps()

    # TODO:  #809 still causes this test to fail.  Comment it back in when
    # that issue is resolved.  (x0 = hex2num('3fce67c02dc03de0'),
    # op = @(x) exp(x)+cos(7*x)+abs(x-x0).)

    ## A test for a blow-up function with large domain. This is to exercise
    # the relevant part in findBlowup@detectEdge.
    f = classicfun_constructor(0, MStruct(domain = [1.0, 2.0]))
    op = x -> tan(x)
    pref.blowup = true
    edge = fun_detectEdge(f, op, 1, 1, pref)
    err = abs(edge - pi / 2)
    @test err < 5 * eps()
end
