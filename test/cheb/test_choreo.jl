using Chebfun, Test

@testset "choreographies" begin
    # A rotating regular triangle gives a circular planar orbit of this radius.
    n = 3
    radius = inv(cbrt(sqrt(3.0)))
    t = trigpts(15*n, [0, 2pi])
    q = cheb.choreo(n, 0, 1.03 .* cis.(t))
    @test abs(abs(q(0.42)) - radius) < 1e-6

    # MATLAB R2025a takes one step from the nearly colliding initial orbit.
    q = cheb.choreo(n, 0, 1e-9 .* cis.(t))
    @test abs(q(0.42)) ≈ 1.000000001 atol=1e-12 rtol=0
    c = vec(trigcoeffs(q))
    @test cheb._cheb_actiongradeval([real(c); imag(c)], n) ≈ 20.307574154141449 atol=1e-12 rtol=0

    # Every nonzero trial point has nonfinite action.
    blocked(c) = (all(iszero, c) ? 0.0 : Inf, [1.0])
    @test_logs (:warn, r"Choreography line search could not find a decreasing step") cheb._cheb_bfgs(blocked, [0.0])

    # A stereographic circle representing an equatorial regular triangle.
    R = 2
    q, xyz = cheb.choreosphere(n, R, 0, R .* cis.(t); nargout=2)
    @test abs(q(0.42)) ≈ R
    # The MATLAB script reconstructs from centered coefficients, shifting
    # this first Fourier mode by π on [0, 2π].
    @test all(isapprox.(xyz(0.42), (-R*cos(0.42), -R*sin(0.42), 0); atol=1e-14))
end
