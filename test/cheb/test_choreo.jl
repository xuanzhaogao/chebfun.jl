using Chebfun, Test
using LinearAlgebra: norm

@testset "choreographies" begin
    # MATLAB R2025a's returned radius for the three-body circle initialized at 1.03.
    n = 3
    t = trigpts(15*n, [0, 2pi])
    q = cheb.choreo(n, 0, 1.03 .* cis.(t))
    @test abs(abs(q(0.42)) - 0.83267866309406957) < 1e-6

    # MATLAB R2025a takes one step from the nearly colliding initial orbit.
    q = cheb.choreo(n, 0, 1e-9 .* cis.(t))
    @test abs(q(0.42)) ≈ 1.000000001 atol=1e-12 rtol=0
    c = vec(trigcoeffs(q))
    @test cheb._cheb_actiongradeval([real(c); imag(c)], n) ≈ 20.307574154141449 atol=1e-12 rtol=0

    # MATLAB R2025a accepts 13 steps from radius 0.001.
    q = cheb.choreo(n, 0, 1e-3 .* cis.(t))
    @test abs(q(0.42)) ≈ 0.75438498976489543 atol=1e-9 rtol=0
    c = vec(trigcoeffs(q))
    action, gradient = cheb._cheb_actiongradeval([real(c); imag(c)], n; nargout=2)
    @test action ≈ 19.789660956576512 atol=1e-8 rtol=0
    c0 = cheb._cheb_initialorbit(1e-3 .* cis.(t), [0, 2pi], length(t))
    _, gradient0 = cheb._cheb_actiongradeval(c0, n; nargout=2)
    @test norm(gradient, Inf) <= 1e-6*(1 + norm(gradient0, Inf))

    # The first step is valid. Every new point in the next search is invalid.
    function blocked(c)
        c[1] == 0 && return 0.0, [-1.0]
        c[1] == 1 && return -0.75, [-0.5]
        return Inf, [-0.5]
    end
    c = @test_logs (:warn, r"Choreography line search could not find a decreasing step") cheb._cheb_bfgs(blocked, [0.0])
    @test c == [1.0]

    # The initial gradient test is absolute and subsequent ones are scaled.
    a = 2.0 - 2.5e-6
    quadratic(c) = (a*c[1]^2/2 - 2*c[1], [a*c[1] - 2])
    @test cheb._cheb_bfgs(quadratic, [0.0]) == [1.0]

    # A large coordinate scales the step tolerance only for that coordinate.
    function shifted_quadratic(c, initial)
        x = c[1] - initial[1]
        return x^2/4 - 1e-4*x, [x/2 - 1e-4, 0.0]
    end
    initial = [1e6, 0.0]
    @test cheb._cheb_bfgs(c -> shifted_quadratic(c, initial), initial) == [1e6 + 1e-4, 0.0]
    initial = [0.0, 1e6]
    @test cheb._cheb_bfgs(c -> shifted_quadratic(c, initial), initial) == [2e-4, 1e6]

    # A stereographic circle representing an equatorial regular triangle.
    R = 2
    q, xyz = cheb.choreosphere(n, R, 0, R .* cis.(t); nargout=2)
    @test abs(q(0.42)) ≈ R
    # The MATLAB script reconstructs from centered coefficients, shifting
    # this first Fourier mode by π on [0, 2π].
    @test all(isapprox.(xyz(0.42), (-R*cos(0.42), -R*sin(0.42), 0); atol=1e-14))

    # MATLAB reaches its gradient tolerance from 0.1 and stops on step size
    # from 1.4. Julia should reach the gradient tolerance from both starts.
    for (radius, reference) in ((0.1, 16.775301090449787), (1.4, 16.77530474172513))
        @testset "spherical circle from radius $radius" begin
            initial = radius .* cis.(t)
            q = cheb.choreosphere(n, R, 0, initial)
            c = vec(trigcoeffs(q))
            action, gradient = cheb._cheb_actiongradevalsphere([real(c); imag(c)], n, 0, R; nargout=2)
            @test action ≈ reference rtol=1e-6
            c0 = cheb._cheb_initialorbit(initial, [0, 2pi], length(t))
            _, gradient0 = cheb._cheb_actiongradevalsphere(c0, n, 0, R; nargout=2)
            @test norm(gradient, Inf) <= 1e-6*(1 + norm(gradient0, Inf))
        end
    end
end
