# Port of tests/misc/test_randnfun.m
# (Julia's random streams differ from MATLAB's: only statistical properties
# and relations between functions drawn from equal seeds are tested, exactly
# as in the MATLAB test.)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using Statistics: mean, std, cov

@testset "misc/randnfun" begin
    pref = chebfunpref()

    Random.seed!(0)
    f = randnfun(0.01)
    @test abs(std(f) - 1) < 0.1
    @test abs(mean(f)) < 0.1

    Random.seed!(0)
    g = randnfun(0.01, 1, [5, 7])
    @test abs(sum(f) - sum(g)) < 1e-3

    A = randnfun(1, 10, [0, 10])
    X = cov(A)
    @test norm(X - X') == 0

    Random.seed!(0); f1 = randnfun("big", 1 / 64, [0, 3])
    Random.seed!(0); f2 = sqrt(2 * 64) * randnfun(1 / 64, 1, [0, 3])
    @test norm(f1 - f2) < 0.2 * norm(f1)

    Random.seed!(0); f1 = randnfun(1, [0, 4])
    Random.seed!(0); f2 = randnfun(1 / 4, [0, 1])
    @test norm(f1([0.8, 1.2]) - f2([0.2, 0.3])) == 0

    f = randnfun(1e6)
    @test norm(diff(f)) < 1e-4

    f = randnfun(Inf)
    @test norm(diff(f)) == 0

    Random.seed!(0)
    f = randnfun(0.01, "trig")
    @test abs(std(f) - 1) < 0.1
    @test abs(mean(f)) < 0.1

    Random.seed!(0)
    g = randnfun(0.01, "trig", 1, [5, 7])
    @test (sum(f) - sum(g)) < 1e-3

    A = randnfun("trig", 1, 10, [0, 10])
    X = cov(A)
    @test norm(X - X') == 0

    f = randnfun("trig") + 1im * randnfun("trig")
    @test abs(f(-0.999) - f(0.999)) < 0.1

    Random.seed!(0); f1 = randnfun(1 / 16, "big", "trig") / (4 * sqrt(2))
    Random.seed!(0); f2 = randnfun(1 / 16, "trig")
    @test norm(f1 - f2) < 0.2 * norm(f1)

    Random.seed!(0); f1 = randnfun(1, [0, 4], "trig")
    Random.seed!(0); f2 = randnfun(1 / 4, [0, 1], "trig")
    @test norm(f1([0.8, 1.2]) - f2([0.2, 0.3])) == 0

    Random.seed!(0); f1 = randnfun([0, 4], "trig")
    Random.seed!(0); f2 = randnfun([4, 8], "trig")
    @test norm(f1([0.8, 1.2]) - f2([4.8, 5.2])) < 1e-14

    f = randnfun(6, "trig")
    @test norm(diff(f)) == 0

    Random.seed!(1); f1 = cumsum(randnfun([7, 17], 0.3, "big"))
    Random.seed!(1); f2 = cumsum(randnfun([7, 17], 0.1, "big"))
    @test mean(f1 - f2) < 0.5

    Random.seed!(0)
    f = randnfun(0.3, "complex", [0, 77])
    @test abs(std(f) - 1) < 0.1
    @test abs(mean(f)) < 0.1

    # test that Brownian motion is normalized properly
    nsamp = 600
    f = randnfun(0.1, [0, 1], "big", nsamp)
    b = cumsum(f); s = sum(b .^ 2, 2) / nsamp
    @test abs(s(1) - 1) < 0.2
    f = randnfun(0.1, [0, 1], "big", "complex", nsamp)
    b = cumsum(f); s = sum(conj(b) .* b, 2) / nsamp
    @test abs(s(1) - 1) < 0.2

    # Test that 'norm' works as well as 'big'
    Random.seed!(7); f = randnfun("norm")
    Random.seed!(7); g = randnfun("big")
    @test f(0.2) == g(0.2)
end
