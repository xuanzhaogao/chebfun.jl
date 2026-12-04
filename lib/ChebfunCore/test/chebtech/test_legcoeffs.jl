# Port of tests/chebtech/test_legcoeffs.m
# (Uses cheb2leg from the toplevel component.)
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, chebpts, legcoeffs, mnorm

@testset "chebtech/legcoeffs" begin
    pref = techPref(ChebTech2)
    tol = 10 * eps()
    for testclass in (ChebTech1, ChebTech2)
        # Test a scalar function (with P_3)
        x = chebpts(testclass, 3)
        f = make(testclass, 0.5 .* (3 .* x .^ 2 .- 1), nothing, pref)
        @test mnorm(legcoeffs(f) - [0 0 1]', Inf) < tol

        # Test a vector function (with [P_1, P_2, P_3])
        x = chebpts(testclass, 3)
        f = make(testclass, [(1 .+ 0 .* x) x 0.5 .* (3 .* x .^ 2 .- 1)], nothing, pref)
        @test mnorm(legcoeffs(f) - Matrix(1.0I, 3, 3), Inf) < tol
    end
end
