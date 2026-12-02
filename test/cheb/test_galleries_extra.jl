using Chebfun, Test

@testset "additional galleries" begin
    f, fa = cheb.gallery("sinefun1"; nargout=2)
    @test f(0.125) ≈ fa(0.125)
    f, fa = cheb.gallery2(:rosenbrock; nargout=2)
    @test f(0.25, 0.5) ≈ fa(0.25, 0.5)
    f, fa = cheb.gallery3("rosenbrock"; nargout=2)
    @test f(0.25, 0.5, 0.75) ≈ fa(0.25, 0.5, 0.75)
    f, fa = cheb.gallerydisk("roundpeg"; nargout=2)
    @test f(0.25, 0.5, "polar") ≈ fa(0.25, 0.5)
    @test_broken cheb.gallerysphere("neamtu")(0.4, 0.9) isa Real # needs spherefun
end
