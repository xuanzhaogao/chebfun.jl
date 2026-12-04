# Port of tests/chebfun3/test_chebfun3f.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

include(joinpath(@__DIR__, "battery.jl"))

@testset "chebfun3/chebfun3f" begin
    pref = chebfunpref()
    # Test that approximations are accurate for the functions in test_battery
    tol = 1e8 * pref.cheb3Prefs.chebfun3eps
    dom = [0, 1, 0, 1, 0, 1]
    for jj in eachindex(C3_BATTERY)
        g = chebfun3(C3_BATTERY[jj], dom, "chebfun3f")
        @test abs(sum3(g) - C3_BATTERY_EXACT[jj]) < tol
    end
end
