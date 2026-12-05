# Port of tests/trigtech/test_constructor.m
# Here, we check populate().  (This function is not user-facing.)
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: techPref, vscale, populate, evalop, chebtech_parseDataInputs, normest, mnorm, MStruct

@testset "trigtech/constructor" begin
    pref = techPref(TrigTech)

    # Initialize with default data:
    data = chebtech_parseDataInputs(MStruct(), nothing)

    # Test on a scalar-valued function:
    pref.refinementFunction = "nested"
    f = x -> tanh(sin(pi * x))
    g = populate(TrigTech(), f, data, pref)
    x = trigpts(TrigTech, maximum(size(g.coeffs)))
    @test norm(evalop(f, x) - g.values, Inf) < 10 * vscale(g)[1] * eps()

    # Test on an array-valued function:
    pref.refinementFunction = "nested"
    f = x -> [exp(sin(pi * x)), sin(cos(4 * pi * x)), cos(pi * x)]
    g = populate(TrigTech(), f, data, pref)
    x = trigpts(TrigTech, maximum(size(g.coeffs)))
    @test mnorm(evalop(f, x) - g.values, Inf) < 10 * maximum(vscale(g) .* eps())

    # Test on a scalar-valued function:
    pref.refinementFunction = "resampling"
    f = x -> tanh(sin(pi * x))
    g = populate(TrigTech(), f, data, pref)
    x = trigpts(TrigTech, maximum(size(g.coeffs)))
    @test norm(evalop(f, x) - g.values, Inf) < 10 * vscale(g)[1] * eps()

    # Test on an array-valued function:
    pref.refinementFunction = "resampling"
    f = x -> [exp(sin(pi * x)), sin(cos(4 * pi * x)), cos(pi * x)]
    g = populate(TrigTech(), f, data, pref)
    x = trigpts(TrigTech, maximum(size(g.coeffs)))
    @test mnorm(evalop(f, x) - g.values, Inf) < 10 * maximum(vscale(g) .* eps())

    # Some other tests:

    # This should fail with an error:
    pass5 = try
        f = x -> sin(pi * x) + NaN
        populate(TrigTech(), f, data, pref)
        false
    catch ME
        ME isa ChebfunError && ME.message == "Cannot handle functions that evaluate to Inf or NaN."
    end
    @test pass5

    # As should this:
    pass6 = try
        f = x -> sin(pi * x) + Inf
        populate(TrigTech(), f, data, pref)
        false
    catch ME
        ME isa ChebfunError && ME.message == "Cannot handle functions that evaluate to Inf or NaN."
    end
    @test pass6

    # Check that things don't crash if pref.minSamples and pref.maxLength are equal.
    pass7 = try
        pref.minSamples = 8
        pref.maxLength = 8
        populate(TrigTech(), x -> sin(pi * x), data, pref)
        true
    catch
        false
    end
    @test pass7

    # Test logical-valued functions:
    f = trigtech(x -> x > -2)
    g = trigtech(1)
    @test normest(f - g) < eps()

    f = trigtech(x -> x < -2)
    g = trigtech(0)
    @test normest(f - g) < eps()

    # R2025a accepts a per-column tolerance in the two-point sample test.
    f = trigtech(x -> (sinpi(x), cospi(x)), nothing,
                 MStruct(chebfuneps=[eps() 1e-4], sampleTest=true))
    @test ishappy(f) && length(f) == 3
    @test feval(f, [0.0, 0.25]) ≈ [0.0 1.0; sinpi(0.25) cospi(0.25)] atol=8eps() rtol=0

    # The sixteenth mode aliases into the initial grid. Only the relaxed
    # tolerance in the second column accepts its off-grid sample error.
    aliased(x) = (sinpi(x), cospi(x) + 1e-5*sinpi(16x))
    for tol in ([eps() 1e-4], [eps(), 1e-4])
        fit = trigtech(aliased, nothing, MStruct(chebfuneps=tol, sampleTest=true, maxLength=17))
        @test ishappy(fit) && length(fit) == 3  # MATLAB R2025a with a row
    end
    tight = trigtech(aliased, nothing,
                     MStruct(chebfuneps=[eps() eps()], sampleTest=true, maxLength=17))
    @test !ishappy(tight)
end
