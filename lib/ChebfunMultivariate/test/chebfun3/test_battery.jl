# Port of tests/chebfun3/test_battery.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

include(joinpath(@__DIR__, "battery.jl"))

@testset "chebfun3/battery" begin
    pref = chebfunpref()
    tol = 1e8 * pref.cheb3Prefs.chebfun3eps

    dom = [0, 1, 0, 1, 0, 1]
    for jj in eachindex(C3_BATTERY)
        # Test construction from the function handle:
        g = chebfun3(C3_BATTERY[jj], dom)
        @test abs(sum3(g) - C3_BATTERY_EXACT[jj]) < tol

        # Test construction from the Chebfun3 object (MATLAB's handle
        # @(x,y,z) g(x,y,z) is vectorised: a VecOp):
        # 1: Without specifying the variable to be separated in Phase 1:
        gv = VecOp((x, y, z) -> g(x, y, z))
        h = chebfun3(gv, dom)
        @test abs(sum3(h) - C3_BATTERY_EXACT[jj]) < tol

        # 2: Different variables specified to be separated in Phase 1.
        h1 = chebfun3(gv, dom, "fiberDim", 1)
        @test abs(sum3(h1) - C3_BATTERY_EXACT[jj]) < tol
        h2 = chebfun3(gv, dom, "fiberDim", 2)
        @test abs(sum3(h2) - C3_BATTERY_EXACT[jj]) < tol
        h3 = chebfun3(gv, dom, "fiberDim", 3)
        @test abs(sum3(h3) - C3_BATTERY_EXACT[jj]) < tol
    end
end
