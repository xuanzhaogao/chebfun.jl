using Chebfun, Test, LinearAlgebra
include("../setup.jl")
using .ChebfunPlotsExt: RecipesBase

@testset "misc/quantumstates plot" begin
    V = chebfun(zero, [-1, 1])
    expected = (0.1 * pi / 2)^2 .* [1, 4]
    @test quantumstates(V, 2) ≈ expected
    activeLines(ax) = [h for h in ax.children if h.Type == "line" &&
                       h.LineStyle != "none" && any(isfinite, h.YData)]
    ax = quantumstates(V, 2; nargout = 0)
    @test ax isa ChebAxes
    if ax isa ChebAxes
        @test get(ax, "Title") == "h =  0.1      2 eigenstates"
        @test get(ax, "TitleFontSize") == 12
        series = RecipesBase.apply_recipe(Dict{Symbol,Any}(), ax)
        @test all(s -> s.plotattributes[:titlefontsize] == 12, series)
        @test get(ax, "XLim") == [-1.1, 1.1]
        @test get(ax, "YLim") ≈ expected[2] .* [-0.05, 1.2]
        curves = activeLines(ax)
        @test length(curves) == 8
        if length(curves) == 8
            @test isequal(curves[1].YData, curves[6].YData)
            @test curves[2].XData == curves[7].XData == [-1, -1]
            @test curves[3].XData == curves[8].XData == [1, 1]
            @test [last(curves[j].YData) for j in 4:5] ≈ expected
        end
        @test !ishold(ax)
    end

    ax = Chebfun.plot([-1, 1], [1, 1])
    hold(ax)
    initialChildren = copy(ax.children)
    @test quantumstates(ax, V, 2, "noplot") ≈ expected
    @test ax.children == initialChildren && isempty(get(ax, "Title"))
    U, D = quantumstates(ax, V, 2; nargout = 2)
    @test diag(D) ≈ expected
    @test size(U) == (1, 2)
    @test first(ax.children) === only(initialChildren)
    @test length(ax.children) > length(initialChildren) && ishold(ax)

    V = chebfun("sin(pi*x/2)^2", "trig")
    ax = quantumstates(V, 3; nargout = 0)
    @test ax isa ChebAxes
    if ax isa ChebAxes
        curves = activeLines(ax)
        @test length(curves) == 5
        @test all(h -> length(h.XData) > 2, curves)
        for curve in curves[2:4]
            lo, hi = extrema(filter(isfinite, curve.YData))
            @test hi - lo > 0.01
        end
    end
end
