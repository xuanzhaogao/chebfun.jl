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
                for h in ax.children
                    h.Type == "line" && (h.Visible = "off")
                end
                face_pixels = render(ax, "hammer-faces"; limits...)
                red = findall(==(0x000000ff), face_pixels)
                blue = findall(==(0x00ff0000), face_pixels)
                green = findall(==(0x0000ff00), with_grid)
                @test min(length(red), length(blue), length(green)) > 100
                if !isempty(red) && !isempty(blue) && !isempty(green)
                    # Include antialiased pixels at the curved map boundary.
                    filled = findall(!=(0x00ffffff), face_pixels)
                    xmin, xmax = extrema(p -> p[1], filled)
                    ymin, ymax = extrema(p -> p[2], filled)
                    @test 1.8 < (xmax - xmin) / (ymax - ymin) < 2.2
                    @test minimum(p -> p[2], red) < minimum(p -> p[2], blue)
                    # The grid lines have finite width, including at the map boundary.
                    @test count(p -> face_pixels[p] != 0x00ffffff, green) > 0.8length(green)
                end
            end
        end
    end
end
