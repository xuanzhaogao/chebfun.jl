# Port of tests/chebtech/test_sum.m (partial example; to be completed by the
# chebtech port).
using Chebfun, Test, LinearAlgebra, Random
using Chebfun: make, vscale

@testset "chebtech/sum" begin
    for testclass in (ChebTech2,)
        pref = Chebfun.techPref(testclass)
        f = make(testclass, x -> exp(x) - 1, nothing, pref)
        @test abs(sum(f)[1] - 0.350402387287603) < 10 * vscale(f)[1] * eps()

        f = make(testclass, x -> 1 / (1 + x^2), nothing, pref)
        @test abs(sum(f)[1] - pi / 2) < 10 * vscale(f)[1] * eps()

        f = make(testclass, x -> cos(1e4 * x), nothing, pref)
        exact = -6.112287777765043e-05
        @test abs(sum(f)[1] - exact) / abs(exact) < 1e6 * vscale(f)[1] * eps()

        z = exp(2 * pi * im / 6)
        f = make(testclass, t -> sinh(t * z), nothing, pref)
        @test abs(sum(f)[1]) < 10 * vscale(f)[1] * eps()
    end
end
