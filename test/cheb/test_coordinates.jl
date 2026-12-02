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
    @test_broken all(f -> abs(f(0.4, 0.9)) <= 1, cheb.xyzsphere()) # needs spherefun
end
