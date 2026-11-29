using Chebfun, Test, LinearAlgebra, Random
using Chebfun: linspace, _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_guide.m
@testset "chebfun2/guide" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb2Prefs.chebfun2eps
    # commands from guide1:
    f = chebfun2((x, y) -> cos(x * y))
    @test abs(sum2(f) - 3.784332281468732) < tol
    x = chebfun2((x, y) -> x, [-2, 3, -4, 4])
    y = chebfun2((x, y) -> y, [-2, 3, -4, 4])
    op = (x, y) -> 1 / (2 + cos(0.25 + x^2 * y + y^2))
    g = (2 + cos(0.25 + x .^ 2 .* y + y .^ 2))
    f = 1 ./ g
    x = linspace(-2, 3, 100)
    y = linspace(-4, 4, 100)
    xx, yy = meshgrid(x, y)
    @test opnorm(f(xx, yy) - op.(xx, yy), Inf) < 200 * tol
    f = chebfun2(z -> sin(z))
    @test abs(f(1 + im) - sin(1 + im)) < tol
    f = chebfun2(z -> sin(z) - sinh(z), 2 * pi * [-1, 1, -1, 1])
    x = linspace(-2 * pi, 2 * pi, 100)
    xx, yy = meshgrid(x)
    @test opnorm(f(xx + im * yy) - f(xx, yy), Inf) < tol
    @test opnorm(f(xx + im * yy) - sin.(xx + im * yy) + sinh.(xx + im * yy), Inf) < 1e3 * tol
    # commands from guide2:
    f = chebfun2((x, y) -> sin(10 * x * y), [0, pi / 4, 0, 3])
    @test norm(sum(f) - chebfun(x -> sin(15 * x)^2 / x / 5, [0, pi / 4])') < tol
    @test norm(sum(f, 2) - chebfun(y -> sin(5 * pi * y / 4)^2 / y / 5, [0, 3])) < tol
    @test abs(sum2(f) - sum(sum(f))) < tol
    F = (x, y) -> exp(-(x^2 + y^2 + cos(4 * x * y)))
    # (I1 = quad2d(F,-1,1,-1,1,'AbsTol',tol) is MATLAB's built-in adaptive
    # cubature of a function handle, not a Chebfun method: not ported.)
    I2 = sum(sum(chebfun2(F)))
    I3 = sum2(chebfun2(F))
    @test_broken false  # pass(9): needs MATLAB built-in quad2d for function handles
    @test abs(I2 - I3) < tol
    @test_broken false  # pass(11): needs MATLAB built-in quad2d for function handles
    f = chebfun2("exp(-(x.^2 + y.^2 +4*x.*y))")
    @test abs(norm(f) - sqrt(sum2(f .^ 2))) < tol
    f = chebfun2((x, y) -> exp(-1 / (sin(x * y) + x)^2))
    g = chebfun2((x, y) -> cos(exp(-1 / (sin(x * y) + x)^2)))
    h = chebfun2((x, y) -> (exp(-1 / (sin(x * y) + x)^2))^5)
    @test norm(cos(f) - g) < tol
    @test norm(f .^ 5 - h) < tol
    runge = chebfun2((x, y) -> 1 / (0.01 + x^2 + y^2))
    @test abs(mean2(runge) - 3.796119578934828) < tol
    @test abs(mean(mean(runge)) - 3.796119578934828) < tol
    f = chebfun2((x, y) -> exp(-(x^2 + 3 * x * y + y^2)))
    @test norm(cumsum(cumsum(f), 2) - cumsum2(f)) < tol
    f = chebfun2((x, y) -> cos(10 * x * y^2) + exp(-x^2)) # chebfun2 object
    C = chebfun(t -> t * exp(10im * t), [0, 1])            # spiral curve
    @test abs(sum(f(C)) - 1.613596461872283) < tol
    # commands from guide4:
    f = chebfun2((x, y) -> sin(x + im * y))   # a holomorphic function
    u = real(f)
    v = imag(f)           # real and imaginary parts
    @test norm(diff(u) - (-diff(v, 1, 2))) < tol
    @test norm(diff(u, 1, 2) - diff(v)) < tol        # Do the Cauchy-Riemann eqns hold?
    d = [0, 1, 0, 2]
    F = chebfun2v((x, y) -> sin(x * y), (x, y) -> cos(y), d)  # calling the constructor
    f = chebfun2((x, y) -> sin(x * y), d)
    g = chebfun2((x, y) -> cos(y), d)
    G = [f; g]
    plaw = abs((2 * norm(F)^2 + 2 * norm(G)^2) - (norm(F + G)^2 + norm(F - G)^2))
    @test plaw < tol
    f = chebfun2((x, y) -> cos(10 * x * y^2) + exp(-x^2))  # chebfun2
    F = gradient(f)                                    # gradient (chebfun2v)
    C = chebfun(t -> t * exp(10im * t), [0, 1])              # spiral curve
    v = integral(F, C)
    ends = f(cos(10), sin(10)) - f(0, 0) # line integral
    @test abs(v - ends) < tol
    # commands from guide6:
    r1 = 1
    r2 = 1 / 3   # inner and outer radius
    d = [0, 2 * pi, 0, 2 * pi]
    u = chebfun2((u, v) -> u, d)
    v = chebfun2((u, v) -> v, d)
    F = [-(r1 + r2 * cos(v)) .* sin(u); (r1 + r2 * cos(v)) .* cos(u); r2 * sin(v)]  # torus
    G = F ./ 3  # full 3D divergence of G is 1 because F = [x;y;z].
    @test abs(integral2(dot(G, normal(F))) - 2 * pi^2 * r1 * r2 .^ 2) < tol
end
