# Port of tests/deltafun/test_plus.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using Chebfun1D: fun_constructor
using ChebfunCore: mnorm, msortperm

@testset "deltafun/plus" begin
    pref = chebfunpref()

    a = -4; b = 4
    # Get the tolerances:
    proximityTol = pref.deltaPrefs.proximityTol
    deltaTol = pref.deltaPrefs.deltaTol

    f1 = fun_constructor(x -> sin(x), MStruct(domain = [a, b]))
    d1 = 0.9 * (a .+ (b - a) * rand(3, 3))
    l1 = 0.9 * (a .+ (b - a) * rand(3))

    f2 = fun_constructor(x -> cos(x), MStruct(domain = [a, b]))
    d2 = 0.9 * (a .+ (b - a) * rand(3, 3))
    l2 = 0.9 * (a .+ (b - a) * rand(3))

    df1 = deltafun(f1, MStruct(deltaMag = d1, deltaLoc = l1))
    df2 = deltafun(f2, MStruct(deltaMag = d2, deltaLoc = l1))

    @test isempty(deltafun() + deltafun())
    @test isempty(deltafun() + df1) && isempty(df1 + deltafun())

    s = df1 + df2
    A = d1 + d2
    idx = msortperm(l1)     # [l1, idx] = sort(l1)
    l1 = l1[idx]
    A = A[:, idx]
    @test mnorm(s.deltaMag - A, Inf) == 0 &&
          mnorm(s.deltaLoc - sort(l1), Inf) == 0 &&
          iszero(f1 + f2 - s.funPart)

    l = rand(5)
    d = rand(3, 5)
    idx = msortperm(l)      # [sl, idx] = sort(l)
    sl = l[idx]
    A = d[:, idx]
    s = deltafun(f1, MStruct(deltaMag = d, deltaLoc = l)) +
        deltafun(f1, MStruct(deltaMag = A, deltaLoc = sl))
    @test mnorm(s.deltaMag - 2 * A, Inf) == 0 &&
          mnorm(s.deltaLoc - sl, Inf) == 0 &&
          iszero(2 * f1 - s.funPart)

    data1 = MStruct()
    data1.deltaMag = [1 2 3 4]
    data1.deltaLoc = [-0.25, 0.5, -0.5, -0.8]
    df1 = deltafun(f1, data1)
    data2 = MStruct()
    data2.deltaMag = [1 2 3 4]
    data2.deltaLoc = [-0.25, 0.6, -0.5, -0.7]
    df2 = deltafun(f2, data2)
    s = df1 + df2
    @test mnorm(s.deltaLoc - [-0.8, -0.7, -0.5, -0.25, 0.5, 0.6], Inf) == 0 &&
          mnorm(s.deltaMag - [4 4 6 2 2 2], Inf) == 0
end
