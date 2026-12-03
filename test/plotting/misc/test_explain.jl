# Tests for explain.m (there is no MATLAB test file; the reference values were
# computed with the local functions of MATLAB R2025a's explain.m).
using Chebfun, Test
include("../setup.jl")

@testset "misc/explain" begin
    e = explain(x -> exp(x) * sin(5x))
    @test length(e.f) == 26 && length(e.g) == 65
    @test e.plateauPoint == 25 && e.j2 == 38
    @test length(e.envelope) == 65 && issorted(e.envelope; rev = true)
    @test length(e.ruler) == e.j2
    # (MATLAB: ruler(end) = 3.7050167588371024e-18, envelope(nf+1) =
    # 1.3183898417423734e-16; these noise-level values depend on the
    # rounding of the FFT.)
    @test abs(e.envelope[27] / 1.3183898417423734e-16 - 1) < 0.2
    @test e.fc == vec(abs.(chebcoeffs(e.f)))

    # The modified standardChop agrees with standardChop:
    e = explain(x -> 1 / (1 + 25x^2))
    @test length(e.f) == 189 && length(e.g) == 257
    e = explain(x -> cos(90 * acos(x)))
    @test length(e.f) == 7 && length(e.g) == 17 && e.plateauPoint == 7 && e.j2 == 15
end
