using Chebfun, Test
include("../setup.jl")

@testset "spherefun/graphics parity" begin
    f = spherefun((x, y, z) -> z)

    @testset "mapped contour fill" begin
        ax = Chebfun.contourf(ChebAxes(), spherefun(1.0), spherefun(2.0), f, [0, 0])
        h = only(ax.output)
        @test extrema(h.XData) == (1.0, 1.0)
        @test extrema(h.YData) == (2.0, 2.0)
        @test collect(extrema(h.ZData)) ≈ [-1, 1]

        g = chebfun2((x, y) -> x)
        gshift = chebfun2((x, y) -> y, [-1, 1, -1, 2])
        @test_throws Chebfun.ChebfunError Chebfun.contourf(ChebAxes(), g, g, gshift)

        # R2025a traverses the equator westward for z and eastward for -z.
        lam = Chebfun.linspace(-pi, pi, 200)
        for (field, longitudes) in ((f, reverse(lam)), (-f, lam))
            C, h = Chebfun.contourf(ChebAxes(), field, [0, 0]; nargout = 2)
            @test size(C) == (2, 201) && C[:, 1] == [0, 200]
            @test maximum(abs, C[1, 2:end] - longitudes) < 1e-14
            @test maximum(abs, C[2, 2:end] .- pi / 2) < 1e-14
            @test h.Fill == "on" && h.LevelList == [0]
        end

        ax = Chebfun.contourf(ChebAxes(), f, "pivots", ".")
        @test any(h -> h.Type == "surface", ax.children)
        h = only(ax.output)
        @test h.Fill == "on" && !isempty(ChebfunMakieExt._makie_layers(h, ax))
    end

    @testset "named contour fill palettes" begin
        x = spherefun((x, y, z) -> x)
        y = spherefun((x, y, z) -> y)
        ax = Chebfun.contourf(ChebAxes(), x, y, x, [-1, 0], "numpts", 24, "LineColor", "none")
        ChebfunMakieExt._axset!(ax, "CLim", [-1, 1])
        ax.props.Colormap = "gray"
        h = only(ax.output)
        gray = ChebfunMakieExt._makie_palette(ax.props.Colormap)
        @test gray == [CairoMakie.RGBf(i / 255, i / 255, i / 255) for i in 0:255]
        @test Set(only(ChebfunMakieExt._makie_layers(h, ax)).attributes.color) ==
              Set((gray[1], gray[129]))

        ax.props.Colormap = "missing_palette"
        fallback = only(ChebfunMakieExt._makie_layers(h, ax))
        ax.props.Colormap = "parula"
        reference = only(ChebfunMakieExt._makie_layers(h, ax))
        @test fallback.draw! === reference.draw! && isequal(fallback.args, reference.args) &&
              isequal(fallback.attributes, reference.attributes)
    end

    @testset "quiver scale and heads" begin
        for (ax, scale) in ((Chebfun.quiver(ChebAxes(), f, f, f), 0.079026077969359954),
                            (Chebfun.quiver(ChebAxes(), spherefunv(f, f, f)), 0.035561735086211979))
            h = only(ax.output)
            x, y, z, u, v, w = ChebfunMakieExt._quiver_scaled(h)
            @test u ≈ h.UData .* scale
            @test v ≈ h.VData .* scale
            @test w ≈ h.WData .* scale
        end

        ax = ChebAxes()
        h = ChebfunMakieExt._mquiver!(ax, [0.0], [0.0], [0.0], [1.0], [1.0], [1.0],
                             "AutoScale", "off"; dim3 = true)
        paths = only(ChebfunMakieExt._makie_layers(h, ax)).args
        @test count(isfinite, paths[1]) == 5
        @test count(i -> all(p -> p[i] == 1, paths), eachindex(paths[1])) == 2
        # MATLAB's Head.VertexData is single precision.
        @test collect(getindex.(paths, 4)) ≈ [0.95022762, 0.97356212, 0.96189487] atol=1e-7
        @test collect(getindex.(paths, 6)) ≈ [0.97356212, 0.95022762, 0.96189487] atol=1e-7
        ChebfunMakieExt._mset!(h, "ShowArrowHead", "off")
        paths = only(ChebfunMakieExt._makie_layers(h, ax)).args
        @test all(p -> isequal(p, [0, 1, NaN]), paths)
    end

    @testset "contour endpoints, level arguments and limits" begin
        # MATLAB R2025a, @spherefun/contour.m, for z on the default grid.
        heights = [-0.800018231695359, -0.600014536191217, -0.400012212270653,
                   -0.20000479527058, 0, 0.20000479527058, 0.400012212270653,
                    0.600014536191217, 0.800018231695357, 1]
        azimuths = Chebfun.linspace(-pi, pi, 200)
        levels = collect(-0.8:0.2:1.0)
        for (draw, radius) in ((Chebfun.contour, ones(10)),
                               (Chebfun.contour3, 1 .+ 0.15 .* levels))
            ax = draw(ChebAxes(), f)
            lines = filter(h -> h.Type == "line", ax.children)
            @test length(lines) == 10
            for (h, z, r) in zip(lines, heights, radius)
                rho = r * sqrt(1 - z^2)
                @test length(h.ZData) == 200
                @test h.XData ≈ rho .* cos.(azimuths) atol=1e-13
                @test h.YData ≈ rho .* sin.(azimuths) atol=1e-13
                @test h.ZData ≈ fill(r * z, 200) atol=1e-13
            end
            @test count(h -> h.Type == "line", draw(ChebAxes(), f, "LevelStep", 0.4).children) == 5
            @test count(h -> h.Type == "line", draw(ChebAxes(), f, 2.7).children) == 2
            @test count(h -> h.Type == "line", draw(ChebAxes(), f, 0.9).children) == 0
        end
        @test contourData(f, "LevelStep", 0.4).levelList ≈ [-0.8, -0.4, 0, 0.4, 0.8]
        @test isempty(contourData(f, "LevelStep", 0).levels)
        @test contourData(f, 2, "LevelStep", 0.4).levels ≈ [-1/3, 1/3]
        @test_throws Chebfun.ChebfunError contourData(f, -0.1)

        ax = Chebfun.contour(ChebAxes(), f)
        @test get(ax, "XLimMode") == get(ax, "YLimMode") == get(ax, "ZLimMode") == "auto"
        @test get(ax, "XLim") == [-1, 1]
        hold(ax, true)
        ChebfunMakieExt._mplot!(ax, [10.0], [0.0], [0.0], "."; dim3 = true)
        @test get(ax, "XLim") == [-1, 10]
        ax = Chebfun.contour3(ChebAxes(), f)
        @test get(ax, "XLimMode") == get(ax, "YLimMode") == get(ax, "ZLimMode") == "manual"
        @test get(ax, "XLim") == [-1.15, 1.15]
    end

    @testset "truecolor surface" begin
        rgb = zeros(8, 8, 3)
        rgb[:, :, 2:3] .= 1
        ax = surf(ChebAxes(), f, "numpts", 8, "CData", rgb)
        h = only(ax.output)
        @test h.CData == rgb
        @test get(ax, "CLim") == [0, 1]
        layer = only(ChebfunMakieExt._makie_layers(h, ax))
        @test layer.draw! === CairoMakie.mesh! &&
              layer.attributes.color == repeat(fill(CairoMakie.RGBAf(0, 1, 1, 1), 49); inner = 4)
        hold(ax, true)
        ChebfunMakieExt._msurface!(ax, "surf", [2.0 3.0; 2.0 3.0])
        @test get(ax, "CLim") == [2, 3]
    end
end
