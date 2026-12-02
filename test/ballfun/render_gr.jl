# Run with Plots available on LOAD_PATH and GKSwstype=100 for headless GR.
using Chebfun, Test
import Plots

Plots.gr()

@testset "BallFun GR surface colormap overrides" begin
    ax = Chebfun.plot(ballfun(2), "WedgeAz")
    mktempdir("/tmp/codex-ballfun") do dir
        for cmap in (:blues, :reds), limits in ((0, 3), (0, 4))
            fig = Plots.plot(ax; c = cmap, clims = limits, colorbar = false)
            expected = Plots.cgrad(cmap)[2 / limits[2]]
            @test length(fig.series_list) == 3 && all(s -> s[:seriestype] == :mesh3d &&
                           all(==(expected), s[:fillcolor]), fig.series_list)
            path = joinpath(dir, "wedge-$(cmap)-$(limits[2]).png")
            Plots.savefig(fig, path)
            @test filesize(path) > 8
        end
    end
end

@testset "BallFunv GR quiver" begin
    v = ballfunv((x, y, z) -> 0.2 + 0.5x, (x, y, z) -> y, (x, y, z) -> z)
    mktempdir("/tmp/codex-ballfun") do dir
        for (scale, dx) in ((2.5, 0.5116568222143078), (0, 0.2), (-1, 0.2))
            ax = Chebfun.quiver(v, "numpts", 5, scale, "r--o")
            fig = Plots.plot(ax; colorbar = false)
            tail, bases = fig.series_list
            @test tail[:x][2] - tail[:x][1] ≈ dx
            @test tail[:linestyle] == :dash && tail[:line_z] == repeat(only(ax.children).Magnitude; inner = 3)
            @test bases[:seriestype] == :scatter3d && bases[:markershape] == :circle
            path = joinpath(dir, "quiver-$scale.png")
            Plots.savefig(fig, path)
            @test filesize(path) > 8
        end
    end
end
