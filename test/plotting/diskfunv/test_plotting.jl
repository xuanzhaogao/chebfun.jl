# Port of tests/diskfunv/test_plotting.m
using Chebfun, Test
include("../setup.jl")
using Chebfun: quiver
@testset "diskfunv/plotting" begin
    F = grad(diskfun((x, y) -> x * cos(y)))
    @test !ishold(quiver(ChebAxes(), F))

    f = diskfun((x, y) -> x)
    g = diskfun((x, y) -> y)
    F = diskfunv(f, g)
    for ax in (quiver(ChebAxes(), 0.5, 0.5, F), quiver(ChebAxes(), [0.5], [0.5], F),
               quiver(ChebAxes(), 0.5, 0.5, f, g), quiver(ChebAxes(), [0.5], [0.5], f, g))
        h = only(ax.output)
        x, y, _, u, v, _ = ChebfunMakieExt._quiver_scaled(h)
        @test [only(x), only(y), only(u), only(v)] ≈ [0.5, 0.5, 0.45, 0.45]
    end
    ax = quiver(ChebAxes(), F, 0, "o", "numpts", 5)
    h = only(ax.output)
    @test h.AutoScale == "off" && h.ShowArrowHead == "off" && h.Marker == "o"
    series = ChebfunMakieExt._makie_alllayers(ax)
    @test any(r -> r.draw! === CairoMakie.lines! &&
                  length(r.args[1]) == 3length(h.XData), series)
    @test any(r -> r.draw! === CairoMakie.scatter! &&
                  r.attributes.marker == :circle &&
                  r.args == (vec(h.XData), vec(h.YData)), series)
    h = only(quiver(ChebAxes(), F, ".", "numpts", 5).output)
    @test h.ShowArrowHead == "off" && h.Marker == "none"
end
