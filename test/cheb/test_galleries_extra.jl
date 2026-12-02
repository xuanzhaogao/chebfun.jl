using Chebfun, Test
using SpecialFunctions: airyai

@testset "additional galleries" begin
    f, fa = cheb.gallery("sinefun1"; nargout=2)
    @test f(0.125) ≈ fa(0.125)
    x = [0.1, 0.2]
    @test fa(x) ≈ [0.7910757253368615, 1.2059788891106302]
    @test fa(reshape(x, 1, :)) ≈ [0.7910757253368615 1.2059788891106302]

    _, fa = cheb.gallery("vandermonde"; nargout=2)
    @test fa(0.5) == [1.0 0.5 0.25 0.125 0.0625 0.03125]
    x = collect(1:6) ./ 10
    expected = [point^degree for point in x, degree in 0:5]
    @test fa(x) ≈ expected
    @test fa(reshape(x, :, 1)) ≈ expected

    f, fa = cheb.gallery2(:rosenbrock; nargout=2)
    @test f(0.25, 0.5) ≈ fa(0.25, 0.5)
    f, fa = cheb.gallery3("rosenbrock"; nargout=2)
    @test f(0.25, 0.5, 0.75) ≈ fa(0.25, 0.5, 0.75)
    f, fa = cheb.gallerydisk("roundpeg"; nargout=2)
    @test f(0.25, 0.5, "polar") ≈ fa(0.25, 0.5)
    if isdefined(Chebfun, :SphereFun)
        @test cheb.gallerysphere("neamtu")(0.4, 0.9) isa Real
    else
        @test_broken cheb.gallerysphere("neamtu")(0.4, 0.9) isa Real # needs spherefun
    end
end

@testset "gallery callbacks on arrays" begin
    x = [0.1 0.2; 0.3 0.4]
    y = x ./ 2
    z = x .+ im .* y
    cases = (
        (cheb.gallery, "runge", (x,), @. 1/(1+x^2)),
        (cheb.gallery, "airy", (x,), airyai.(x)),
        (cheb.gallerytrig, "sinefun1", (x,), @. 1.75 + sin(16*pi*x)),
        (cheb.gallery2, "airycomplex", (z,), airyai.(z)),
        (cheb.gallery2, "rosenbrock", (x, y), @. (1-x)^2 + 100*(y-x^2)^2),
        (cheb.gallery3, "rosenbrock", (x, y, y),
            @. 100*(y-x^2)^2 + (x-1)^2 + 100*(y-y^2)^2 + (y-1)^2),
        (cheb.gallerydisk, "roundpeg", (x, 4*y), @. 1/(1+(8*y)^100)),
        (cheb.galleryball, "gaussian", (x, y, y, 0, 0, 0),
            @. exp(-20*((x+0.5)^2 + 2*y^2))),
        (cheb.galleryball, "wave", (x, y, y), @. cos(10*x+5*y)^2*(1-x^2-2*y^2)),
    )
    for (gallery, name, args, expected) in cases
        @testset "$gallery/$name" begin
            _, fa = gallery(name; nargout=2)
            @test size(fa(args...)) == size(expected)
            @test fa(args...) ≈ expected rtol=1e-13
        end
    end

    # MATLAB sums across harmonics and returns a column for either input orientation.
    points = vec(x)
    gibbs = [sum(4*sin(k*t)/(pi*k) for k in 1:2:19) for t in points]
    weierstrass = [sum(cos(4^k*t)/2^k for k in 1:8) for t in points]
    for (name, expected) in (("gibbs", gibbs), ("weierstrass", weierstrass))
        @testset "$name" begin
            _, fa = cheb.gallerytrig(name; nargout=2)
            @test fa(points) isa Vector
            @test fa(points) ≈ expected rtol=1e-13
            for input in (reshape(points, 1, :), reshape(points, :, 1))
                @test size(fa(input)) == (length(points), 1)
                @test fa(input) ≈ reshape(expected, :, 1) rtol=1e-13
            end
        end
    end

    if isdefined(Chebfun, :SphereFun)
        _, fa = cheb.gallerysphere("neamtu"; nargout=2)
        @test size(fa(x, y, y)) == size(x)
        @test fa(x, y, y) ≈ (@. 1 + x^8 + exp(2*y^3) + exp(2*y^2) + 10*x*y^2) rtol=1e-13
    end
end
