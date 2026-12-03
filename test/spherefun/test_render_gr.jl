# Plots is optional. Run these pixel checks with Plots on the test load path.
using Chebfun, Test
if Base.find_package("Plots") !== nothing
    import Plots

    @testset "spherefun/GR rendering" begin
        withenv("GKSwstype" => "100", "GKS_WSTYPE" => "100") do
            Plots.gr()
            mktempdir() do path
                function render(ax, name; kwargs...)
                    p = Plots.plot(ax; size = (320, 220), dpi = 100, legend = false,
                                   background_color = :white, kwargs...)
                    file = joinpath(path, name * ".png")
                    Plots.savefig(p, file)
                    _, _, pixels = Plots.GR.readimage(file)
                    return pixels .& 0x00ffffff
                end

                x = spherefun((x, y, z) -> x)
                z = spherefun((x, y, z) -> z)
                x_pixels = render(Chebfun.plot(x, "numpts", 48), "x")
                z_pixels = render(Chebfun.plot(z, "numpts", 48), "z")
                @test x_pixels != z_pixels

                # The north and south halves of the Hammer ellipse have distinct
                # colors, and the green graticule follows the ellipse.
                ax = surf(z, "projection", "hammer", "numpts", 48, "grid", "g-")
                ax.props.Colormap = [0 0 1; 1 0 0]
                limits = (; xlims = Tuple(get(ax, "XLim")), ylims = Tuple(get(ax, "YLim")))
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
                # GR antialiases the thin grid lines. Measure green coverage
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
                ax = Chebfun.contourf(x, y, x, [-1, 0], "numpts", 24, "LineColor", "none")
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

                ax = Chebfun.contourf(z, "pivots", ".", [0, 0])
                h = only(ax.output)
                with_fill = render(ax, "pivot-fill")
                h.Visible = "off"
                @test with_fill != render(ax, "pivot-only")

                rgb = zeros(8, 8, 3)
                rgb[:, :, 2:3] .= 1
                ax = surf(z, "numpts", 8, "CData", rgb)
                ax.props.Colormap = [1 0 0; 0 0 1]
                @test count(==(0x00ffff00), render(ax, "rgb")) > 100
            end
        end
    end
else
    @info "Skipping SphereFun GR rendering tests. Plots.jl is required."
end
