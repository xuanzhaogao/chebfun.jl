@testset "BallFun CairoMakie plot entry points" begin
    for (args, nsurfaces) in (((), 5), (("WedgeAz",), 3), (("WedgePol",), 5))
        fig = CairoMakie.plot(ballfun(2), args...)
        @test fig.axis isa CairoMakie.Axis3
        @test length(rendered_plots(fig)) == nsurfaces
        @test all(p -> p isa CairoMakie.Mesh, rendered_plots(fig))
    end
end

@testset "BallFun CairoMakie colormap overrides" begin
    ax = Chebfun.plot(ChebAxes(), ballfun(2), "WedgeAz")
    mktempdir() do dir
        for cmap in (:Blues, :Reds), limits in ((0, 3), (0, 4))
            fig = CairoMakie.plot(ax; colormap = cmap, colorrange = limits)
            palette = CairoMakie.to_colormap(cmap)
            expected = palette[min(floor(Int, length(palette) * 2 / limits[2]) + 1, length(palette))]
            @test length(rendered_plots(fig)) == 3 && all(p -> p isa CairoMakie.Mesh &&
                           all(==(expected), p.color[]), rendered_plots(fig))
            path = joinpath(dir, "wedge-$(cmap)-$(limits[2]).png")
            CairoMakie.save(path, fig.figure)
            @test filesize(path) > 8
            @test length(unique(CairoMakie.FileIO.load(path))) > 2
        end
    end
end

@testset "BallFunv CairoMakie quiver" begin
    v = ballfunv((x, y, z) -> 0.2 + 0.5x, (x, y, z) -> y, (x, y, z) -> z)
    mktempdir() do dir
        for (scale, dx) in ((2.5, 0.5116568222143078), (0, 0.2), (-1, 0.2))
            args = ("numpts", 5, scale, "r--o")
            ax = Chebfun.quiver(ChebAxes(), v, args...)
            fig = CairoMakie.plot(v, args...)
            shafts, bases = rendered_plots(fig)
            # Inspect Float64 coordinates before Makie's conversion to points.
            layer = first(ChebfunMakieExt._makie_alllayers(ax))
            x = layer.args[1]
            @test x[2] - x[1] ≈ dx
            @test shafts isa CairoMakie.Lines && shafts.linestyle[] == CairoMakie.Makie.to_linestyle(:dash)
            magnitudes = repeat(only(ax.children).Magnitude; inner = 3)
            @test layer.attributes.color == magnitudes
            @test shafts.color[] == Float32.(magnitudes)
            @test bases isa CairoMakie.Scatter &&
                  bases.marker[] == CairoMakie.Makie.to_spritemarker(:circle)
            path = joinpath(dir, "quiver-$scale.png")
            CairoMakie.save(path, fig.figure)
            @test filesize(path) > 8
            @test length(unique(CairoMakie.FileIO.load(path))) > 2
        end
    end
end
