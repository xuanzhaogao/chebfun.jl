# Plots of the CHEBFUN2, CHEBFUN2V, CHEBFUN3, CHEBFUN3V and ADCHEBFUN classes
# (the graphics parts of their MATLAB plotting methods, on top of the data
# functions of those components), and their recipes.
using Chebfun, Test, LinearAlgebra
include("setup.jl")
using .ChebfunPlotsExt: RecipesBase
using Chebfun: ChebAxes

function _cls_series(obj, args...)
    out = RecipesBase.RecipeData[]
    for rd in RecipesBase.apply_recipe(Dict{Symbol,Any}(), obj, args...)
        if length(rd.args) == 1 && rd.args[1] isa ChebAxes
            append!(out, RecipesBase.apply_recipe(rd.plotattributes, rd.args[1]))
        elseif length(rd.args) == 1 && rd.args[1] isa AbstractVector{<:ChebAxes}
            append!(out, RecipesBase.apply_recipe(rd.plotattributes, rd.args[1]))
        else
            push!(out, rd)
        end
    end
    return out
end

@testset "plotting/classes" begin
    # ---- CHEBFUN2 ----
    f = chebfun2((x, y) -> exp(cos(10 * x * y)))
    ax = surf(f)
    h = ax.output[1]
    @test h.Type == "surface" && size(h.ZData) == (200, 200)
    @test h.FaceColor == "interp" && h.EdgeColor == "none" && h.EdgeAlpha == 0.5
    @test get(ax, "xlim") == [-1, 1] && ax.props.View == [-37.5, 30.0]
    ax = Chebfun.plot(f)
    @test ax.output[1].Type == "surface"
    ax = Chebfun.plot(f, ".-r")
    @test ax.children[1].Type == "rectangle" && ax.output[1][1].Marker == "."
    @test ax.output[1][1].Color == [1.0, 0.0, 0.0]
    @test length(ax.output[1][1].XData) == length(f)
    ax = Chebfun.plot(f, "zebra")
    @test ax.props.Colormap == [0 0 0; 1 1 1]
    ax = Chebfun.plot(chebfun2((x, y) -> exp(im * (x + y))))
    @test ax.props.View == [0.0, 90.0] && size(ax.props.Colormap) == (600, 3)
    ax = Chebfun.contour(f)
    @test ax.output[1].Type == "contour" && !isempty(ax.output[1].LevelList)
    ax = Chebfun.contour(f, [0.5, 1.0, 2.0])
    @test ax.output[1].LevelList == [0.5, 1.0, 2.0]
    @test Chebfun.contourf(f).output[1].Fill == "on"
    @test contour3(f).output[1].ZLocation == "data"
    ax = Chebfun.contour(f, "pivots", ".k")
    @test any(c -> c.Type == "rectangle", ax.children) && ax.children[end].Type == "contour"
    ax = waterfall(f)
    @test ax.output[1].MeshStyle == "row"
    ax = waterfall(f, "-")
    @test !isempty(ax.output[1])
    ax = pivotplot(f)
    @test ax.props.YScale == "log" && ax.output[1][1].YData ≈ abs.(Chebfun.pivots(f))
    @test pivotplot(f, "loglog").props.XScale == "log"
    axs = plotcoeffs(f)
    @test length(axs) == 2 && axs[1].props.Title == "Column slices"
    ax = plotcoeffs2(f)
    @test ax.output[1].Type == "stem" && ax.props.ZScale == "log"
    ax = Chebfun.surface(f)
    @test length(ax.output) == 2 && ax.props.View == [0.0, 90.0]
    g = chebfun2((x, y) -> y)
    ax = Chebfun.quiver(f, g)
    q = ax.output[1]
    @test q.Type == "quiver" && size(q.UData) == (10, 10)
    F = vcat(chebfun2((x, y) -> x), chebfun2((x, y) -> y), chebfun2((x, y) -> x * y))
    ax = surf(F)
    @test size(ax.output[1].ZData) == (200, 200)
    ax = quiver3(F)
    @test ax.output[1].Type == "quiver" && !isempty(ax.output[1].WData)

    # ---- CHEBFUN3 ----
    f3 = chebfun3((x, y, z) -> exp(x + y * z))
    ax = slice(f3, 0.1, 0.2, 0.3)
    @test length(ax.output[1]) == 3 && all(h -> h.FaceColor == "interp", ax.output[1])
    @test all(ax.output[1][3].ZData .== 0.3)
    # (MATLAB's slice interpolates linearly between the grid planes.)
    @test maximum(abs.(ax.output[1][3].CData .- exp.(ax.output[1][3].XData .+
                                                     ax.output[1][3].YData .* 0.3))) < 1e-2
    ax = Chebfun.plot(f3)
    @test length(ax.output[1]) == 6
    ax = isosurface(f3, "noslider")
    @test length(ax.output[1]) == 3 && ax.props.Title == "Three level surfaces"
    frames = scan(f3)
    @test length(frames) == 9
    @test length(scan(f3, 2, "hold")) == 1
    axs = surf(f3)
    @test length(axs) == 3
    ax = coreplot(f3)
    @test ax.output[1].Type == "scatter"
    axs = plotcoeffs(f3)
    @test length(axs) == 3 && axs[2].props.Title == "Rows"
    F3 = vcat(f3, f3, f3)
    @test quiver3(F3).output[1].Type == "quiver"
    # A parametrised volume: the six faces as CHEBFUN2 surfaces.
    dom = [0, 1, 0, 2pi, pi / 4, pi / 2]
    r = chebfun3((r, t, p) -> r, dom)
    t = chebfun3((r, t, p) -> t, dom)
    p = chebfun3((r, t, p) -> p, dom)
    density = sin(10 * t) .* cos(10 * r) + 1
    ax = Chebfun.plot(r .* cos(t) .* cos(p), r .* sin(t) .* cos(p), r .* sin(p), density)
    @test length(ax.output[1]) == 6 && all(h -> h.Type == "surface", ax.output[1])

    # ---- ADCHEBFUN ----
    u = Chebfun.adchebfun(chebfun(sin))
    @test length(Chebfun.plot(u).output[1]) == 1
    @test loglog(Chebfun.adchebfun(chebfun(exp, [1, 2]))).props.XScale == "log"

    # ---- Recipes ----
    ax = ChebAxes()
    subplots = RecipesBase.apply_recipe(Dict{Symbol,Any}(), [ax, ax])
    @test [rd.plotattributes[:subplot] for rd in subplots] == [1, 2]
    @test any(rd -> rd.plotattributes[:seriestype] == :surface, _cls_series(f))
    @test any(rd -> rd.plotattributes[:seriestype] == :contour, _cls_series(Chebfun.contour(f)))
    @test any(rd -> rd.plotattributes[:seriestype] == :quiver,
              _cls_series(Chebfun.quiver(f, g)))
    @test !isempty(_cls_series(F))
    @test !isempty(_cls_series(f3))
    @test !isempty(_cls_series(u))
    sr = _cls_series(plotcoeffs(f))
    @test Set(rd.plotattributes[:subplot] for rd in sr) == Set([1, 2])
    A = [chebfun(sin) chebfun(cos)]
    @test !isempty(_cls_series(chebmatrix(Any[chebfun(sin) chebfun(cos)])))
end
