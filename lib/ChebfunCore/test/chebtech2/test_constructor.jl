# Port of tests/chebtech2/test_constructor.m
# Here, we check populate().  (This function is not user-facing.)
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: populate, chebpts, coeffs2vals, vscale, techPref, chebtech_parseDataInputs, normest, mnorm

@testset "chebtech2/constructor" begin
    T = ChebTech2
    # Get preferences:
    pref = techPref(T)
    # Set the tolerance:
    tol = 100 * pref.chebfuneps

    # Initialize with default data:
    data = chebtech_parseDataInputs(MStruct())

    # Test on a scalar-valued function:
    pref.extrapolate = false
    pref.refinementFunction = "nested"
    f = x -> sin(x)
    g, _ = populate(chebtech2(), f, data, pref)
    x = chebpts(T, size(g.coeffs, 1))
    values = coeffs2vals(T, g.coeffs)
    @test mnorm(f.(x) - values, Inf) < tol
    @test abs(vscale(g)[1] - sin(1)) < eps() && g.ishappy && eps() < tol

    pref.extrapolate = true
    pref.refinementFunction = "nested"
    g, _ = populate(chebtech2(), f, data, pref)
    x = chebpts(T, size(g.coeffs, 1))
    values = coeffs2vals(T, g.coeffs)
    @test mnorm(f.(x) - values, Inf) < tol
    @test mnorm(vscale(g) .- sin(1), Inf) < tol

    pref.extrapolate = false
    pref.refinementFunction = "resampling"
    g, _ = populate(chebtech2(), f, data, pref)
    x = chebpts(T, size(g.coeffs, 1))
    values = coeffs2vals(T, g.coeffs)
    @test mnorm(f.(x) - values, Inf) < tol
    @test abs(vscale(g)[1] - sin(1)) < eps()

    pref.extrapolate = true
    pref.refinementFunction = "resampling"
    g, _ = populate(chebtech2(), f, data, pref)
    x = chebpts(T, size(g.coeffs, 1))
    values = coeffs2vals(T, g.coeffs)
    @test mnorm(f.(x) - values, Inf) < tol
    @test mnorm(vscale(g) .- sin(1), Inf) < tol

    # Test on an array-valued function:
    f = x -> [sin(x), cos(x), exp(x)]
    F = x -> [sin.(x) cos.(x) exp.(x)]
    for (ex, rf) in ((false, "nested"), (true, "nested"), (false, "resampling"),
                     (true, "resampling"))
        pref.extrapolate = ex
        pref.refinementFunction = rf
        g, _ = populate(chebtech2(), f, data, pref)
        x = chebpts(T, size(g.coeffs, 1))
        values = coeffs2vals(T, g.coeffs)
        @test mnorm(F(x) - values, Inf) < tol
    end

    # Some other tests:

    # This should fail with an error:
    msg = try
        populate(chebtech2(), x -> x + NaN, data, pref)
        ""
    catch ME
        ME.message
    end
    @test msg == "Too many NaNs/Infs to handle."

    # As should this:
    msg = try
        populate(chebtech2(), x -> x + Inf, data, pref)
        ""
    catch ME
        ME.message
    end
    @test msg == "Too many NaNs/Infs to handle."

    # Test that the extrapolation option avoids endpoint evaluations.
    function Fend(x)
        if abs(x) == 1
            error("Extrapolate should prevent endpoint evaluation.")
        end
        return sin(x)
    end
    pref.extrapolate = true
    ok = try
        populate(chebtech2(), x -> [Fend(x), Fend(x)], data, pref)
        true
    catch
        false
    end
    @test ok
    pref.extrapolate = false

    # Check that things don't crash if pref.minSamples and pref.maxLength are equal.
    ok = try
        pref.minSamples = 8
        pref.maxLength = 8
        populate(chebtech2(), sin, data, pref)
        true
    catch
        false
    end
    @test ok

    # Test logical-valued functions:
    f = chebtech2(x -> x > -2)
    g = chebtech2(1)
    @test normest(f - g) < eps()

    f = chebtech2(x -> x < -2)
    g = chebtech2(0)
    @test normest(f - g) < eps()
end
