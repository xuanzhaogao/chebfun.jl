# Optional renderer tests with Plots available on the test load path.
using Chebfun, Test
if Base.find_package("Plots") === nothing
    @info "Skipping BallFun GR rendering tests. Plots.jl is required."
else
    import Plots

    withenv("GKSwstype" => "100", "GKS_WSTYPE" => "100") do
        Plots.gr()

        @testset "BallFun GR plot entry points" begin
            for (args, nsurfaces) in (((), 5), (("WedgeAz",), 3), (("WedgePol",), 5))
                fig = Plots.plot(ballfun(2), args...)
                @test length(fig.series_list) == nsurfaces
                @test all(s -> s[:seriestype] == :mesh3d, fig.series_list)
            end
        end

        @testset "BallFun GR surface colormap overrides" begin
            ax = Chebfun.plot(ballfun(2), "WedgeAz")
            mktempdir() do dir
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
            mktempdir() do dir
                for (scale, dx) in ((2.5, 0.5116568222143078), (0, 0.2), (-1, 0.2))
                    args = ("numpts", 5, scale, "r--o")
                    ax = Chebfun.quiver(v, args...)
                    fig = Plots.plot(v, args...; colorbar = false)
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
    end
end
