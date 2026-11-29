# Port of tests/chebfun3v/test_integral2.m
using Chebfun, Test, LinearAlgebra

@testset "chebfun3v/integral2" begin
    pref = chebfunpref()
    tol = 1e4 * pref.cheb3Prefs.chebfun3eps

    # needs chebfun2: chebfun2v constructor, normal, dot and sum2
    @test_broken begin
        # Surface parametrisation (unit disk in xy-plane)
        S = chebfun2v((r, phi) -> r * cos(phi), (r, phi) -> r * sin(phi), (r, phi) -> 0 * r,
                      [0, 1, 0, 2 * pi])

        # Constant vector field [0; 0; 1]
        F = chebfun3v((x, y, z) -> 0 * x, (x, y, z) -> 0 * y, (x, y, z) -> 0 * x + 1)

        # Flux integral, exact value is pi:
        I = integral2(F, S)

        abs(I - pi) < tol
    end
end
