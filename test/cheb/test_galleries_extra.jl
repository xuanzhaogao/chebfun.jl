using Chebfun, Test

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
    @test_broken cheb.gallerysphere("neamtu")(0.4, 0.9) isa Real # needs spherefun
end
