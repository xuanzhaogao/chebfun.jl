# Port of tests/chebtech1/test_constructor.m
# Here, we check populate().  (This function is not user-facing.)
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: populate, chebpts, coeffs2vals, vscale, techPref, chebtech_parseDataInputs, normest, mnorm

@testset "chebtech1/constructor" begin
    T = ChebTech1
    # Get preferences:
    pref = techPref(T)

    # Initialize with default data:
    data = chebtech_parseDataInputs(MStruct())

    # Test on a scalar-valued function:
    pref.refinementFunction = "nested"
    f = x -> sin(x)
    g, _ = populate(chebtech1(), f, data, pref)
    x = chebpts(T, length(g.coeffs))
    values = coeffs2vals(T, g.coeffs)
    @test mnorm(f.(x) - values, Inf) < 10 * vscale(g)[1] * eps()

    # Test on an array-valued function:
    pref.refinementFunction = "nested"
    f = x -> [sin(x), cos(x), exp(x)]
    F = x -> [sin.(x) cos.(x) exp.(x)]
    g, _ = populate(chebtech1(), f, data, pref)
    x = chebpts(T, size(g.coeffs, 1))
    values = coeffs2vals(T, g.coeffs)
    @test mnorm(F(x) - values, Inf) < 10 * maximum(vscale(g) * eps())

    # Test on a scalar-valued function:
    pref.refinementFunction = "resampling"
    f = x -> sin(x)
    g, values = populate(chebtech1(), f, data, pref)
    x = chebpts(T, size(values, 1))
    @test mnorm(f.(x) - values, Inf) < 10 * vscale(g)[1] * eps()

    # Test on an array-valued function:
    pref.refinementFunction = "resampling"
    f = x -> [sin(x), cos(x), exp(x)]
    g, values = populate(chebtech1(), f, data, pref)
    x = chebpts(T, size(values, 1))
    @test mnorm(F(x) - values, Inf) < 10 * maximum(vscale(g) * eps())

    # Some other tests:

    # This should fail with an error:
    msg = try
        populate(chebtech1(), x -> x + NaN, data, pref)
        ""
    catch ME
        ME.message
    end
    @test msg == "Too many NaNs/Infs to handle."

    # As should this:
    msg = try
        populate(chebtech1(), x -> x + Inf, data, pref)
        ""
    catch ME
        ME.message
    end
    @test msg == "Too many NaNs/Infs to handle."

    # Check that things don't crash if pref.minSamples and pref.maxLength are equal.
    ok = try
        pref.minSamples = 8
        pref.maxLength = 8
        populate(chebtech1(), sin, data, pref)
        true
    catch
        false
    end
    @test ok

    # Test logical-valued functions:
    f = chebtech1(x -> x > -2)
    g = chebtech1(1)
    @test normest(f - g) < eps()

    f = chebtech1(x -> x < -2)
    g = chebtech1(0)
    @test normest(f - g) < eps()
end
