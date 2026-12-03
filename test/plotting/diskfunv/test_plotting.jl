# Port of tests/diskfunv/test_plotting.m
using Chebfun, Test
include("../setup.jl")
using Chebfun: quiver
using .ChebfunPlotsExt: RecipesBase
@testset "diskfunv/plotting" begin
    F = grad(diskfun((x, y) -> x * cos(y)))
    @test !ishold(quiver(F))

    f = diskfun((x, y) -> x)
    g = diskfun((x, y) -> y)
    F = diskfunv(f, g)
    for ax in (quiver(0.5, 0.5, F), quiver([0.5], [0.5], F),
               quiver(0.5, 0.5, f, g), quiver([0.5], [0.5], f, g))
        h = only(ax.output)
        x, y, _, u, v, _ = ChebfunPlotsExt._quiver_scaled(h)
        @test [only(x), only(y), only(u), only(v)] ≈ [0.5, 0.5, 0.45, 0.45]
    end
    ax = quiver(F, 0, "o", "numpts", 5)
    h = only(ax.output)
    @test h.AutoScale == "off" && h.ShowArrowHead == "off" && h.Marker == "o"
    series = RecipesBase.apply_recipe(Dict{Symbol,Any}(), ax)
    @test any(r -> r.plotattributes[:seriestype] == :path &&
                  get(r.plotattributes, :arrow, nothing) == false, series)
    @test any(r -> r.plotattributes[:seriestype] == :scatter &&
                  r.plotattributes[:markershape] == :circle &&
                  r.args == (vec(h.XData), vec(h.YData)), series)
    h = only(quiver(F, ".", "numpts", 5).output)
    @test h.ShowArrowHead == "off" && h.Marker == "none"
end
