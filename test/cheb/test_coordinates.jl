using Chebfun, Test

@testset "coordinate functions" begin
    @test cheb.x()(0.25) ≈ 0.25
    x, y = cheb.xy()
    @test x(0.25, 0.5) ≈ 0.25
    @test y(0.25, 0.5) ≈ 0.5
    x, y, z = cheb.xyz()
    @test x(0.25, 0.5, 0.75) ≈ 0.25
    @test y(0.25, 0.5, 0.75) ≈ 0.5
    @test z(0.25, 0.5, 0.75) ≈ 0.75
    x, y = cheb.xydisk()
    @test x(0.25, 0.5) ≈ 0.25
    @test y(0.25, 0.5) ≈ 0.5
    x, y, z = cheb.xyzsphere()
    @test x(0.4, 0.9) ≈ sin(0.9) * cos(0.4) atol=1e-14 rtol=0
    @test y(0.4, 0.9) ≈ sin(0.9) * sin(0.4) atol=1e-14 rtol=0
    @test z(0.4, 0.9) ≈ cos(0.9) atol=1e-14 rtol=0
end
