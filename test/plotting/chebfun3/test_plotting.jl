# Port of tests/chebfun3/test_plotting.m
using Chebfun, Test, LinearAlgebra
include("../setup.jl")

@testset "chebfun3/plotting" begin
    f1 = chebfun3((x, y, z) -> x * y * z, [-1, 2, -1, 2, -1, 2])
    # exp(cos(i x y z)) = exp(cosh(x y z)) is real-valued, as in MATLAB.
    f2 = chebfun3((x, y, z) -> exp(cos(1im * x * y * z)))

    FigureAxisPlot = CairoMakie.Makie.FigureAxisPlot
    for (f, name) in ((f1, "nonstandard domain"), (f2, "hyperbolic cosine field"))
        @testset "$name" begin
            for (sample, draw, result_type, argsets) in (
                (plotData, Chebfun.plot, FigureAxisPlot, ((),)),
                (sliceData, Chebfun.slice, FigureAxisPlot, (("noslider",), (0.5, -0.3, 0.9), ())),
                (isosurfaceData, Chebfun.isosurface, FigureAxisPlot, (("noslider",), ([0.5, -0.6],), ())),
                (scanData, Chebfun.scan, AbstractVector{<:FigureAxisPlot},
                 ((), (1,), (1, "hold"), (3,), ("hold",), (2, "hold"))),
                (surfData, Chebfun.surf, CairoMakie.Figure, ((),)),
            ), args in argsets
                @testset "$draw$args" begin
                    @test begin
                        sample(f, args...)
                        true
                    end
                    @test draw(f, args...) isa result_type
                end
            end
        end
    end

    @testset "mapped domain" begin
        dom = [0, 1, 0, 2pi, pi / 4, pi / 2]
        r = chebfun3((r, t, p) -> r, dom)
        t = chebfun3((r, t, p) -> t, dom)
        p = chebfun3((r, t, p) -> p, dom)
        x = r .* cos(t) .* cos(p)
        y = r .* sin(t) .* cos(p)
        z = r .* sin(p)
        density = sin(10 * t) .* cos(10 * r) + 1
        @test begin
            plotData(x, y, z, density)
            true
        end
        @test Chebfun.plot(x, y, z, density) isa FigureAxisPlot
    end
end
