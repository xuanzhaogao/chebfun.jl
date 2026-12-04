# Port of tests/trigtech/test_happinessCheck.m
using ChebfunCore, Test
using ChebfunCore: make, techPref, happinessCheck, evalop

@testset "trigtech/happinessCheck" begin
    pref = techPref(TrigTech)

    # Set the tolerance:
    tol = 50 * pref.chebfuneps

    # Test on a scalar-valued function:
    x = trigpts(TrigTech, 33)
    let omega = 8
        f = x -> sin(omega * pi * x)
        g = make(TrigTech, evalop(f, x))
        ishappy, tail = happinessCheck(g, f, nothing, nothing, pref)
        @test tail == 2 * omega + 1
        @test ishappy
    end

    # Test on an array-valued function:
    let omega = 7
        f = x -> [sin(pi * x), cos(floor(omega / 2) * pi * x), (sin(omega * pi * x) + cos(omega * pi * x))]
        g = make(TrigTech, evalop(f, x))
        ishappy, tail = happinessCheck(g, f, nothing, nothing, pref)
        @test tail == 2 * omega + 1
        @test ishappy
    end

    k = 4 * 8 # Multiple of four;
    m = k ÷ 4
    x = trigpts(TrigTech, k + 1)
    f = x -> sin((k + m + 1) * pi * x)

    # This should be happy, as aliasing fools the happiness test:
    pref.sampleTest = 0
    g = make(TrigTech, evalop(f, x))
    ishappy, tail = happinessCheck(g, f, nothing, nothing, pref)
    @test ishappy && tail == 2 * m + 1

    # This should be unhappy, as sampletest fixes things:
    pref.sampleTest = 1
    g = make(TrigTech, evalop(f, x))
    ishappy, tail = happinessCheck(g, f, nothing, nothing, pref)
    @test !ishappy && tail == 33
end
