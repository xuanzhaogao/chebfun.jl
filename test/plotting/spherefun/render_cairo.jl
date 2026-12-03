@testset "spherefun/CairoMakie rendering" begin
    mktempdir() do path
        function render(ax, name; kwargs...)
            p = CairoMakie.plot(ax; figure = (; size = (320, 220), backgroundcolor = :white), kwargs...)
            file = joinpath(path, name * ".png")
            CairoMakie.save(file, p.figure; px_per_unit = 1)
            pixels = permutedims(CairoMakie.FileIO.load(file))
            return map(pixels) do pixel
                r = round(UInt32, 255 * CairoMakie.Colors.red(pixel))
                g = round(UInt32, 255 * CairoMakie.Colors.green(pixel))
                b = round(UInt32, 255 * CairoMakie.Colors.blue(pixel))
                (b << 16) | (g << 8) | r
            end
        end

        x = spherefun((x, y, z) -> x)
        z = spherefun((x, y, z) -> z)
        x_pixels = render(Chebfun.plot(ChebAxes(), x, "numpts", 48), "x")
        z_pixels = render(Chebfun.plot(ChebAxes(), z, "numpts", 48), "z")
        @test x_pixels != z_pixels

        # The north and south halves of the Hammer ellipse have distinct
        # colors, and the green graticule follows the ellipse.
        ax = surf(ChebAxes(), z, "projection", "hammer", "numpts", 48, "grid", "g-")
        ax.props.Colormap = [0 0 1; 1 0 0]
        limits = (; axis = (; limits = (Tuple(get(ax, "XLim")), Tuple(get(ax, "YLim")))))
        with_grid = render(ax, "hammer"; limits...)
        grid = filter(h -> h.Type == "line", ax.children)
        @test length(grid) == 38
        @test all(h -> length(h.XData) == 48 && h.LineWidth == 0.5 &&
                       h.Color == [0, 1, 0], grid)
        for h in grid
            h.Visible = "off"
        end
        face_pixels = render(ax, "hammer-faces"; limits...)
        red = findall(==(0x000000ff), face_pixels)
        blue = findall(==(0x00ff0000), face_pixels)
        # Cairo antialiases the thin grid lines. Measure green coverage
        # in full-pixel equivalents so partial pixels contribute.
        green_coverage(pixel) = max(0, Int((pixel >> 8) & 0xff) -
            max(Int(pixel & 0xff), Int((pixel >> 16) & 0xff))) / 255
        coverage = green_coverage.(with_grid)
        total_green = sum(coverage)
        @test min(length(red), length(blue), total_green) > 100
        if !isempty(red) && !isempty(blue) && total_green > 0
            # Include antialiased pixels at the curved map boundary.
            filled = findall(!=(0x00ffffff), face_pixels)
            xmin, xmax = extrema(p -> p[1], filled)
            ymin, ymax = extrema(p -> p[2], filled)
            @test 1.8 < (xmax - xmin) / (ymax - ymin) < 2.2
            @test minimum(p -> p[2], red) < minimum(p -> p[2], blue)
            # The grid lines have finite width, including at the map boundary.
            @test sum(coverage[face_pixels .!= 0x00ffffff]) > 0.8total_green
        end

        # A curvilinear grid uses the mapped coordinates of the filled bands.
        y = spherefun((x, y, z) -> y)
        ax = Chebfun.contourf(ChebAxes(), x, y, x, [-1, 0], "numpts", 24, "LineColor", "none")
        ax.props.Colormap = [0 0 1; 1 0 0]
        mapped_pixels = render(ax, "mapped-fill")
        @test count(==(0x00ff0000), mapped_pixels) > 100
        @test count(==(0x000000ff), mapped_pixels) > 100
        ax.props.Colormap = "gray"
        ax.props.CLim = [-1.0, 1.0]
        ax.props.CLimMode = "manual"
        gray_pixels = render(ax, "mapped-fill-gray")
        @test count(==(0x00000000), gray_pixels) > 100
        @test count(==(0x00808080), gray_pixels) > 100

        ax = Chebfun.contourf(ChebAxes(), z, "pivots", ".", [0, 0])
        h = only(ax.output)
        with_fill = render(ax, "pivot-fill")
        h.Visible = "off"
        @test with_fill != render(ax, "pivot-only")

        rgb = zeros(8, 8, 3)
        rgb[:, :, 2:3] .= 1
        ax = surf(ChebAxes(), z, "numpts", 8, "CData", rgb)
        ax.props.Colormap = [1 0 0; 0 0 1]
        @test count(==(0x00ffff00), render(ax, "rgb")) > 100
    end
end
