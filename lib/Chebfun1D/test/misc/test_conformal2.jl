# Port of tests/misc/test_conformal2.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra

@testset "misc/conformal2" begin
    pref = chebfunpref()

    # Save the current warning state and then clear it
    lastmsg, lastid = lastwarn()
    lastwarn("")

    # First example from help text:
    z = chebfun(z -> exp(1im * pi * z), "trig")
    C1 = z .* abs(1 + 0.1 * z^4); C2 = 0.5 * z .* abs(1 + 0.2 * z^3)
    f, finv, rho = conformal2(C1, C2)

    @test (abs(rho - 0.539197) < 1e-3) && (abs(finv(f(1 + 0.1im)) - (1 + 0.1im)) < 1e-3)
end
