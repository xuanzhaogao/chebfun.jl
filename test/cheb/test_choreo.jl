using Chebfun, Test
using LinearAlgebra: norm

@testset "choreographies" begin
    dom = [0, 2pi]
    n = 3
    t = trigpts(15*n, dom)
    @testset "planar circle from radius 1.03" begin
        initial = 1.03 .* cis.(t)
        q = cheb.choreo(n, 0, initial)
        @test abs(q(0.42)) ≈ cbrt(inv(sqrt(3))) atol=1e-6 rtol=0
        c = vec(trigcoeffs(q))
        action, gradient = cheb._cheb_actiongradeval([real(c); imag(c)], n; nargout=2)
        @test action ≈ 19.604328173642948 rtol=1e-6
        c0 = cheb._cheb_initialorbit(initial, dom, length(t))
        _, gradient0 = cheb._cheb_actiongradeval(c0, n; nargout=2)
        @test norm(gradient, Inf) <= 1e-6*(1 + norm(gradient0, Inf))
    end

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
    c0 = cheb._cheb_initialorbit(1e-3 .* cis.(t), dom, length(t))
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

    # Even a small step relative to the starting coordinates can leave a
    # gradient above tolerance.
    function shifted_quadratic(c, initial)
        x = c[1] - initial[1]
        return x^2/4 - 1e-4*x, [x/2 - 1e-4, 0.0]
    end
    initial = [1e6, 0.0]
    @test cheb._cheb_bfgs(c -> shifted_quadratic(c, initial), initial) == [1e6 + 2e-4, 0.0]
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
            c0 = cheb._cheb_initialorbit(initial, dom, length(t))
            _, gradient0 = cheb._cheb_actiongradevalsphere(c0, n, 0, R; nargout=2)
            @test norm(gradient, Inf) <= 1e-6*(1 + norm(gradient0, Inf))
        end
    end

    for (w, reference) in ((0, 71.331244434666644), (1.2, 77.8873211474094))
        @testset "planar five-body figure-eight with w=$w" begin
            n = 5
            t = trigpts(15*n, dom)
            initial = cos.(t) + 0.5im*sin.(2t)
            q = cheb.choreo(n, w, initial)
            c = vec(trigcoeffs(q, length(t)))
            action, gradient = cheb._cheb_actiongradeval([real(c); imag(c)], n, w; nargout=2)
            @test action ≈ reference rtol=1e-6
            c0 = cheb._cheb_initialorbit(initial, dom, length(t))
            _, gradient0 = cheb._cheb_actiongradeval(c0, n, w; nargout=2)
            @test norm(gradient, Inf) <= 1e-6*(1 + norm(gradient0, Inf))
        end
    end

    @testset "spherical five-body figure-eight" begin
        n = 5
        t = trigpts(15*n, dom)
        initial = cos.(t) + 0.5im*sin.(2t)
        q = cheb.choreosphere(n, R, 0, initial)
        c = vec(trigcoeffs(q))
        action, gradient = cheb._cheb_actiongradevalsphere([real(c); imag(c)], n, 0, R; nargout=2)
        @test action ≈ 61.803543923114418 rtol=1e-6
        c0 = cheb._cheb_initialorbit(initial, dom, length(t))
        _, gradient0 = cheb._cheb_actiongradevalsphere(c0, n, 0, R; nargout=2)
        @test norm(gradient, Inf) <= 1e-6*(1 + norm(gradient0, Inf))
    end
end
