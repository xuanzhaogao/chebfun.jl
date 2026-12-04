# Port of tests/chebtech/test_isnan.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref

@testset "chebtech/isnan" begin
    pref = techPref(ChebTech2)
    p = pref
    for testclass in (ChebTech1, ChebTech2)
        # Test a scalar-valued function:
        f = make(testclass, x -> x, nothing, p)
        @test !isnan(f)

        # Test an array-valued function:
        f = make(testclass, x -> [x, x^2], nothing, p)
        @test !isnan(f)

        # Artificially construct and test a NaN-valued function:
        f = make(testclass, NaN)
        @test isnan(f)

        # Test a NaN scalar-valued function:
        res = try
            f = make(testclass, x -> x + NaN)
            isnan(f)
        catch ME
            lowercase(ME.message) == lowercase("Too many NaNs/Infs to handle.")
        end
        @test res

        # Test a NaN array-valued function:
        res = try
            g = make(testclass, x -> [x, x + NaN])
            isnan(g)
        catch ME
            lowercase(ME.message) == lowercase("Too many NaNs/Infs to handle.")
        end
        @test res
    end
end
