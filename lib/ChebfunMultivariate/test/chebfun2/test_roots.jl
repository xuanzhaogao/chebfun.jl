using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_roots.m
@testset "chebfun2/roots" begin
    tol = 1e-12  # rank 1 curves
    tol2 = 1e-8  # rank >1 curves, disjoint
    tol3 = 1e-4  # rank >1 curves, noncircular
    tol4 = 1e-2  # intersecting curves, not properly disentangled
    # First we check separable functions, i.e., rank 1:
    f = chebfun2((x, y) -> 1 / 2 - y)
    r = roots(f)
    exact = chebfun(x -> x + im / 2)
    @test norm(r - exact) < tol
    f = chebfun2((x, y) -> 1 / 2 - x)
    r = roots(f)
    exact = chebfun(x -> im * x + 1 / 2)
    @test norm(r - exact) < tol
    f = chebfun2((x, y) -> x * y)
    r = roots(f)
    exact = chebfun(x -> [x, im * x])
    @test norm(r - exact) < tol
    f = chebfun2((x, y) -> cos(5 * pi * x))
    s = roots(squeeze(f))
    r = roots(f)
    exact = chebfun()
    for j in 1:length(s)
        sj = s[j]
        exact = horzcat(exact, chebfun(x -> sj + im * x))
    end
    @test norm(r - exact) < tol
    f = chebfun2((x, y) -> x * (y - 1 / 2), [-2, 2, -3, 5])
    r = roots(f)
    exact = [chebfun(x -> 2 * x + im / 2) chebfun(x -> im * (4 * (x + 1) - 3))]
    @test norm(r - exact) < tol
    # Next we move to functions of rank > 1
    f = chebfun2((x, y) -> x^2 + y^2 - 1 / 4)
    c = roots(f)
    arclength = sum(abs(diff(c)))
    err = arclength - pi
    @test abs(err) < tol2
    area = abs(sum(real(c) .* diff(imag(c))))
    err = area - pi / 4
    @test abs(err) < tol2
    f = chebfun2((x, y) -> x^2 + (10 * y)^2 - 1 / 4)
    c = roots(f)
    arclength = sum(abs(diff(c)))
    err = arclength - 2.031987090050447
    @test abs(err) < tol3
    area = abs(sum(real(c) .* diff(imag(c))))
    err = area - pi / 40
    @test abs(err) < tol3
    f = chebfun2((x, y) -> (x - 1)^2 + y^2 - 1 / 4)
    c = roots(f)
    arclength = sum(abs(diff(c)))
    err = arclength - pi / 2
    @test abs(err) < tol2
    f = chebfun2((x, y) -> (x - 1)^2 + (y + 1)^2 - 1 / 4)
    c = roots(f)
    arclength = sum(abs(diff(c)))
    err = arclength - pi / 4
    @test abs(err) < tol2
    r = 1 / pi  # this radius gives circumference 2
    x = chebfun2((x, y) -> x)
    y = chebfun2((x, y) -> y)
    ## One circle
    f = x .^ 2 + y .^ 2 - r^2
    c = roots(f)
    arclength = sum(abs(diff(c)))
    err = arclength - 2
    @test abs(err) < tol2
    ## Two circles
    f = x .^ 2 + y .^ 2 - r^2
    g = (x - 0.6) .^ 2 + (y - 0.5) .^ 2 - r^2
    c = roots(f .* g)
    arclength = sum(abs(diff(c)))
    err = vec(arclength) .- [2, 2]
    @test norm(err, Inf) < tol2
    ## Intersecting circles
    f = x .^ 2 + y .^ 2 - r^2
    g = (x - 0.2) .^ 2 + (y - 0.5) .^ 2 - r^2
    c = roots(f .* g)
    arclength = sum(abs(diff(c)))
    err = sum(arclength) - 4
    @test abs(err) < tol4
    ## A circle and a line
    f = x .^ 2 + y .^ 2 - r^2
    w = exp(x) - 1.2
    c = roots(f .* w)
    arclength = sum(abs(diff(c)))
    err = sum(arclength) - 4
    @test abs(err) < tol4
    ## Concentric circles (well separated)
    f = chebfun2((x, y) -> (x^2 + y^2 - 0.25) * (x^2 + y^2 - 0.300))
    c = roots(f)
    arclength = sum(abs(diff(c)))
    err = vec(arclength) .- pi .* [sqrt(0.300 / 0.250), 1]
    @test norm(err, Inf) < tol2
    ## Concentric circles (less well separated)
    f = chebfun2((x, y) -> (x^2 + y^2 - 0.25) * (x^2 + y^2 - 0.260))
    c = roots(f)
    arclength = sum(abs(diff(c)))
    err = vec(arclength) .- pi .* [sqrt(0.260 / 0.250), 1]
    @test norm(err, Inf) < tol2
    f = chebfun2((x, y) -> (x^2 + y^2 - 1 / 4) * ((x - 1.1)^2 + (y - 3)^2 - 1 / 4), [-1.3, 1.1, -0.9, 3])
    c = roots(f)
    arclength = sum(abs(diff(c)))
    err = sum(arclength) - 1.25 * pi
    @test abs(err) < tol2
    f = chebfun2((x, y) -> 1e100 * (x^2 + y^2 - 1 / 4))
    c = roots(f)
    arclength = sum(abs(diff(c)))
    err = arclength - pi
    @test abs(err) < tol2
    f = chebfun2((x, y) -> 1e100 * (x^2 + y^2 - 1 / 4))
    area = abs(sum(real(c) .* diff(imag(c))))
    err = area - pi / 4
    @test abs(err) < tol2
    f = chebfun2((x, y) -> y - sin(x), [-pi, pi, -1.1, 1.3])
    c = roots(f)
    arclength = sum(abs(diff(c)))
    err = arclength - 7.640395578055424035
    @test abs(err) < tol2
    f = chebfun2((x, y) -> x - tanh(y))
    c = roots(f)
    arclength = sum(abs(diff(c)))
    err = arclength - 2.53182746833076
    @test abs(err) < tol2
    f = chebfun2((x, y) -> y - x^2)
    c = roots(f)
    arclength = sum(abs(diff(c)))
    err = arclength - 2.957885715089195
    @test abs(err) < tol2
    f = chebfun2((x, y) -> y^2 - x^2 - 0.1, [-1, 1, -1.5, 1.5])  # hyperbola
    c = roots(f)
    arclength = sum(abs(diff(c)))
    err = vec(arclength) .- [1, 1] .* 2.51829399795912
    @test norm(err, Inf) < tol2
    f = chebfun2((x, y) -> y^2 - x^2)  # cross
    c = roots(f)
    arclength = sum(abs(diff(c)))
    err = vec(arclength) .- [1, 1] .* sqrt(8)
    @test norm(err, Inf) < tol4
end
