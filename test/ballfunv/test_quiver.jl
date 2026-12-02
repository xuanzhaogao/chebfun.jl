using Chebfun, Test

@testset "ballfunv quiver" begin
    v = ballfunv((x, y, z) -> x, (x, y, z) -> y, (x, y, z) -> z)
    ax = Chebfun.quiver(v, "numpts", 5)
    q = only(ax.children)
    @test q.AutoScaleFactor == 2.5
    @test q.UData ≈ q.XData
    @test q.VData ≈ q.YData
    @test q.WData ≈ q.ZData
    @test q.Magnitude ≈ sqrt.(q.UData .^ 2 + q.VData .^ 2 + q.WData .^ 2)
    @test ax.props.CLim ≈ [0, 1]

    ax = quiver3(v, 0, "r", "numpts", 5)
    q = only(ax.children)
    @test q.AutoScale == "off"
    @test q.Color == [1, 0, 0]
    @test !hasproperty(q, :Magnitude)
end
