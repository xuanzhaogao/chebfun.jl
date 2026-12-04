# Port of tests/chebtech/test_turbo.m
# Test file for chebtech "turbo" option.
using ChebfunCore, Test, LinearAlgebra, SpecialFunctions
using ChebfunCore: make, techPref

@testset "chebtech/turbo" begin
    pref = techPref(ChebTech2)
    prefTurbo = copy(pref)
    prefTurbo.useTurbo = true

    for testclass in (ChebTech1, ChebTech2)
        # Check that the right number of coefficients were calculated.
        f_plain = make(testclass, exp, nothing, pref)
        f_turbo = make(testclass, exp, nothing, prefTurbo)
        @test length(f_turbo) == 2 * length(f_plain)

        # Make sure real-ness is respected.
        @test isreal(f_turbo)

        # Do a rough check on the coefficients' absolute accuracy.
        rho = exp(abs(log(eps())) / length(f_plain))^(2 / 3)
        k = collect(0:(length(f_turbo)-1))
        c_turbo = f_turbo.coeffs
        c_exact = 2 .* besseli.(k, 1)
        c_exact[1] = c_exact[1] / 2
        err = abs.(c_turbo - c_exact)
        tol = 1e2 * eps() .* rho .^ (-k)
        @test all(err .< tol)

        # Try an array-valued example.
        f_plain = make(testclass, x -> [exp(x), 1 / (x + 5)], nothing, pref)
        f_turbo = make(testclass, x -> [exp(x), 1 / (x + 5)], nothing, prefTurbo)
        @test length(f_turbo) == 2 * length(f_plain)
        @test isreal(f_turbo)

        rho = exp(abs(log(eps())) / length(f_plain))^(2 / 3)
        k = collect(0:(length(f_turbo)-1))
        c_turbo = f_turbo.coeffs
        c_ex1 = 2 .* besseli.(k, 1)
        c_ex1[1] = c_ex1[1] / 2
        c_ex2 = (1 / sqrt(6)) .* ((-1) .^ k) ./ ((5 + sqrt(24)) .^ k)
        c_ex2[1] = 1 / (2 * sqrt(6))
        c_exact = [c_ex1 c_ex2]
        err = abs.(c_turbo - c_exact)
        tol = 1e2 * eps() .* rho .^ (-k)
        @test all(err .< tol)

        # Check behavior in the presence of fixedLength.
        prefTurboFixed = copy(prefTurbo)
        prefTurboFixed.fixedLength = 75
        f_plain = make(testclass, exp, nothing, pref)
        f_turbo = make(testclass, exp, nothing, prefTurboFixed)
        @test length(f_turbo) == 75

        rho = exp(abs(log(eps())) / length(f_plain))^(2 / 3)
        k = collect(0:(length(f_turbo)-1))
        c_turbo = f_turbo.coeffs
        c_exact = 2 .* besseli.(k, 1)
        c_exact[1] = c_exact[1] / 2
        err = abs.(c_turbo - c_exact)
        tol = 1e2 * eps() .* rho .^ (-k)
        @test all(err .< tol)

        # Check behavior in the presence of fixedLength with an array-valued
        # input.
        f_plain = make(testclass, x -> [exp(x), 1 / (x + 5)], nothing, pref)
        f_turbo = make(testclass, x -> [exp(x), 1 / (x + 5)], nothing, prefTurboFixed)
        @test length(f_turbo) == 75

        rho = exp(abs(log(eps())) / length(f_plain))^(2 / 3)
        k = collect(0:(length(f_turbo)-1))
        c_turbo = f_turbo.coeffs
        c_ex1 = 2 .* besseli.(k, 1)
        c_ex1[1] = c_ex1[1] / 2
        c_ex2 = (1 / sqrt(6)) .* ((-1) .^ k) ./ ((5 + sqrt(24)) .^ k)
        c_ex2[1] = 1 / (2 * sqrt(6))
        c_exact = [c_ex1 c_ex2]
        err = abs.(c_turbo - c_exact)
        tol = 1e2 * eps() .* rho .^ (-k)
        @test all(err .< tol)
    end
end
