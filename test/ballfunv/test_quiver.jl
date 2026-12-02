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

    x, y, z, u, vscaled, w = Chebfun._quiver_scaled(q)
    d, f, (xs, ys, zs) = only(Chebfun._plots_series(q, ax))
    @test f[:seriestype] == :path3d
    @test length(xs) == 7length(x)
    @test (xs[1:7:end], ys[1:7:end], zs[1:7:end]) == (x, y, z)
    @test (xs[2:7:end], ys[2:7:end], zs[2:7:end]) == (x + u, y + vscaled, z + w)
    @test (xs[5:7:end], ys[5:7:end], zs[5:7:end]) == (x + u, y + vscaled, z + w)
    @test any(!iszero, xs[4:7:end] - xs[6:7:end])
    @test d[:line_z] == repeat(q.Magnitude; inner = 7)

    ax = Chebfun.quiver(v, "--o", "numpts", 5, "LineWidth", 2)
    q = only(ax.children)
    (tail, markers) = Chebfun._plots_series(q, ax)
    @test q.ShowArrowHead == "off"
    @test tail[1][:linestyle] == :dash
    @test tail[1][:linewidth] == 4
    @test tail[1][:line_z] == repeat(q.Magnitude; inner = 3)
    @test markers[1][:markershape] == :circle
    @test markers[1][:marker_z] == q.Magnitude
    @test markers[3] == (x, y, z)

    ax = Chebfun.quiver(v, ".", "numpts", 5)
    q = only(ax.children)
    @test q.ShowArrowHead == "off" && q.Marker == "none"
    @test length(only(Chebfun._plots_series(q, ax))[3][1]) == 3length(x)

    ax = quiver3(v, 0, "r", "numpts", 5)
    q = only(ax.children)
    @test q.AutoScale == "off"
    @test q.Color == [1, 0, 0]
    @test !hasproperty(q, :Magnitude)

    ax = Chebfun.quiver(v, "r--o", "numpts", 5)
    q = only(ax.children)
    @test q.Color == [1, 0, 0] && !hasproperty(q, :Magnitude)
    @test q.LineStyle == "--" && q.Marker == "o"
end
