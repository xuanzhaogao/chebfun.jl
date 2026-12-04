# Port of tests/chebtech/test_mldivide.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, vscale

@testset "chebtech/mldivide" begin
    pref = techPref(ChebTech2)
    for testclass in (ChebTech1, ChebTech2)
        # Basic correctness checks.

        # We get a known exact solution in this case.
        f = make(testclass, x -> sin(x), nothing, pref)
        x = f \ f
        err = f - x * f
        @test abs(x[1] - 1) < 10 * vscale(f)[1] * eps()
        @test maximum(abs.(vec(err.coeffs))) < 10 * vscale(f)[1] * eps()

        # Same here.
        f = make(testclass, x -> [sin(x), cos(x)], nothing, pref)
        g = make(testclass, x -> sin(x + pi / 4), nothing, pref)
        tol_f = 10 * maximum(vscale(f) * eps())
        tol_g = 10 * maximum(vscale(f) * eps())
        x = f \ g
        err = g - f * x
        @test maximum(abs.(x - [1 / sqrt(2); 1 / sqrt(2)])) < max(tol_f, tol_g)
        @test maximum(abs.(vec(err.coeffs))) < max(tol_f, tol_g)

        # A known least-squares solution.
        f = make(testclass, x -> [1.0, x, x^2, x^3], nothing, pref)
        g = make(testclass, x -> x^4 + x^3 + x + 1, nothing, pref)
        tol_f = 10 * maximum(vscale(f) * eps())
        tol_g = 10 * maximum(vscale(f) * eps())
        x = f \ g
        @test maximum(abs.(x - [32 / 35; 1; 6 / 7; 1])) < 1e1 * max(tol_f, tol_g)

        # Check error conditions.

        # mldivide doesn't work between a CHEBTECH and a non-CHEBTECH.
        id = try
            f = make(testclass, x -> [sin(x), cos(x), exp(x)], nothing, pref)
            f \ 2
            ""
        catch ME
            ME isa ChebfunError ? ME.identifier : string(ME)
        end
        @test id == "CHEBFUN:CHEBTECH:mldivide:chebtechMldivideUnknown"
    end
end
