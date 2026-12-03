# Tests of the plotting data functions not covered by the ported MATLAB tests
# (tech-level plots, fill, spy, plotregion, arrowplot, movie, sound,
# phaseplot, logos, scribble2, chebsnake helpers) and of the RecipesBase
# recipes.  The data of these calls agree with MATLAB R2025a (see
# NOTES-plotting.md); the checks below pin down their structure.
using Chebfun, Test, LinearAlgebra
include("setup.jl")
using .ChebfunPlotsExt: RecipesBase
using Chebfun: ChebAxes, plotData

function _series(obj, args...; kw...)
    out = RecipesBase.RecipeData[]
    for rd in RecipesBase.apply_recipe(Dict{Symbol,Any}(kw...), obj, args...)
        if length(rd.args) == 1 && rd.args[1] isa ChebAxes
            append!(out, RecipesBase.apply_recipe(rd.plotattributes, rd.args[1]))
        else
            push!(out, rd)
        end
    end
    return out
end

@testset "plotting/plots" begin
    f = chebfun(sin)
    far1 = chebfun(x -> [sin(x), cos(x), exp(x)], [-1, 0, 1])
    fqr1 = Chebfun.cheb2quasi(far1)

    # ---- @chebfun/plotData ----
    data = plotData(chebfun(sin, [-1, 0, 1]))
    @test size(data.xLine) == (1004, 1)       # NaN, 501 points, NaN, 501 points
    @test findall(isnan, vec(data.xLine)) == [1, 503]
    @test data.xLim == [-1, 1] && data.defaultXLim == 1 && data.defaultYLim == 1
    @test isequal(vec(data.xJumps), [NaN, 0, 0, NaN])
    data = plotData(far1)
    @test size(data.yLine) == (1004, 3)
    data = plotData(chebfun(sin), chebfun(cos), chebfun(exp))
    @test size(data.zLine, 1) == size(data.xLine, 1) && all(isnan, data.zJumps)
    # Filled-area samples retain the original line data with jump gaps filled.
    smooth = plotData(f)
    x, y = area(f)
    @test x == vec(smooth.xLine[[2; 2:end], :])
    @test y == smooth.yLine[[2; 2:end], :]
    parametric = plotData(f, chebfun(cos))
    x, y = area(f, chebfun(cos))
    @test x == vec(parametric.xLine[[2; 2:end], :])
    @test y == parametric.yLine[[2; 2:end], :]
    x, y = area(chebfun([t -> 0.0, t -> 2.0], [-1, 0, 1]))
    @test x[503] == x[504] == 0 && y[503, 1] == 1
    @test area(ChebFun()) === nothing

    # ---- Tech-level plots ----
    t = f.funs[1].onefun
    ax = Chebfun.plot(t)
    h1, h2 = ax.output
    @test h2[1].Marker == "o" && h2[1].LineStyle == "none"   # 'o' when length < 257
    @test h2[1].XData == Chebfun.chebpts(length(t))
    @test h2[1].Color != h1[1].Color                          # (no ColorOrderIndex reset)
    ax = Chebfun.plot(t, "r--x")
    @test ax.output[2][1].Marker == "x" && ax.output[1][1].LineStyle == "--"
    ax = Chebfun.plot(f.funs[1])
    @test get(ax, "xlim") == [-1, 1] && ax.props.YLimMode == "manual"
    s = chebfun(x -> 1 / (1 + x), "exps", [-1, 0])
    ax = Chebfun.plot(s.funs[1].onefun)
    @test get(ax, "ylim") == [-10, 10]
    ax = plot3(t, t, t)
    @test !isempty(ax.output[1][1].ZData)
    xd = chebfun(x -> x)
    fd = xd + Chebfun.dirac(xd) + 2 * Chebfun.dirac(xd - 0.5)
    ax = Chebfun.plot(fd.funs[1])
    @test length(ax.children) == 2 + 2 * 2
    @test ax.children[5].YData == [0, 2] && ax.children[6].Marker == "^"
    # (As in MATLAB, @classicfun/plot of a constant sets equal y-limits: an error.)
    @test_throws ChebfunError Chebfun.plot((Chebfun.dirac(xd)).funs[1])
    ax = plotcoeffs(fd.funs[1])
    @test ax.props.Title == "Chebyshev coefficients"
    @test_throws ChebfunError plotcoeffs(f, "b", f, "r")

    # chebpolyplot (deprecated) = plotcoeffs:
    Chebfun.warning_off("CHEBFUN:chebpolyplot:deprecated")
    @test chebpolyplot(f).output[1][1].YData == plotcoeffs(f).output[1][1].YData

    # ---- surf, surfc, mesh ----
    ax = surf(far1, [0, 1, 3])
    h = ax.output[1]
    @test h.Type == "surface" && size(h.ZData) == (3, 1004)
    @test h.YData[:, 1] == [0, 1, 3] && h.FaceColor == "interp" && h.EdgeColor == "none"
    @test ax.props.View == [-37.5, 30.0]
    ax = surfc(fqr1)
    @test [x.Type for x in ax.output[1]] == ["surface", "contour"]
    ax = Chebfun.mesh(far1)
    @test ax.output[1].FaceColor == [1.0, 1.0, 1.0] && ax.output[1].EdgeColor == "flat"
    @test size(ax.output[1].ZData, 2) == length(plotData(far1).xPoints)
    # One column: SURF is a WATERFALL.
    @test length(surf(f).output[1]) == 2
    @test_throws ChebfunError surf(fqr1, [1, 2])

    # ---- fill ----
    fcircle = chebfun(cos, [0, 2pi])
    gcircle = chebfun(sin, [0, 2pi])
    ax = fill(fcircle, gcircle, "r")
    h = ax.output[1][1]
    @test h.Type == "patch" && h.FaceColor == [1.0, 0.0, 0.0] && !any(isnan, h.XData)
    @test_throws ChebfunError fill(fqr1, fqr1, "r")

    emptyax = ChebAxes()
    for dims in ((2,), (2, 1, 3), ((2, 1),), (Base.OneTo(2),))
        expected = fill(nothing, dims...)
        axes = Base.fill(emptyax, dims...)
        @test size(axes) == size(expected) && all(a -> a === emptyax, axes)
    end

    numeric = ([1 2 3], [1 3 1], "b")
    curve = (fcircle, gcircle, "r")
    for (args, i) in (((numeric..., curve...), 1), ((curve..., numeric...), 2))
        @test begin
            patches = fill(args...).output[1]
            length(patches) == 2 && all(p -> p.Type == "patch", patches) &&
                patches[i].FaceColor == [0.0, 0.0, 1.0] &&
                patches[i].XData == vec(numeric[1]) && patches[i].YData == vec(numeric[2]) &&
                patches[3-i].FaceColor == [1.0, 0.0, 0.0]
        end
    end

    second_numeric = ([4 5 6], [2 4 2], "g")
    @test begin
        patches = fill(numeric..., second_numeric..., curve...).output[1]
        [p.Type for p in patches] == ["patch", "patch", "patch"] &&
            [p.FaceColor for p in patches] == [[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]] &&
            patches[1].XData == vec(numeric[1]) && patches[1].YData == vec(numeric[2]) &&
            patches[2].XData == vec(second_numeric[1]) && patches[2].YData == vec(second_numeric[2]) &&
            patches[3].XData == h.XData && patches[3].YData == h.YData
    end

    dims = (2, 1, Base.OneTo(2), 1, 2)
    for value in (3, numeric[1])
        allocated = Base.fill(value, dims...)
        @test size(allocated) == (2, 1, 2, 1, 2) && all(a -> a === value, allocated)
    end

    # ---- spy ----
    ax = Chebfun.spy(far1)
    @test length(ax.children) == 3 && ax.props.YDir == "reverse"
    @test get(ax, "xlim") == [0, 4] && ax.props.XTick == [1, 2, 3]
    @test isequal(ax.children[1].YData, [-1, -0.02, NaN, 0.02, 1])
    ax = Chebfun.spy(fqr1, "ro")
    @test length(ax.children) == 4            # 3 lines, and the root of sin

    # ---- plotregion ----
    u = chebfun([sin, cos, exp], [-2, -1, 0, 1])
    ax = plotregion(u)
    h = ax.output[1]
    @test length(h) == 4 && h[end].Marker == "+" && h[end].XData == [-2, -1, 0, 1]
    @test ax.props.Legend == ["1", "2", "3"]
    ax = plotregion(u, 1e-10, [1, 3], "numpts", 50, "legends", 0)
    @test length(ax.output[1]) == 3 && length(ax.output[1][1].XData) == 50
    @test ax.props.Legend === nothing
    Chebfun.warning_off("CHEBFUN:CHEBFUN:chebellipseplot:deprecated")
    @test length(chebellipseplot(u).output[1]) == 4
    @test_throws ChebfunError plotregion(far1)

    # ---- arrowplot ----
    tt = chebfun(t -> t, [0, 6])
    ax = arrowplot(exp((-0.2 + 3im) * tt), "markersize", 4)
    arrows = filter(x -> x.Type == "arrowshape", ax.children)
    @test length(arrows) == 1 && arrows[1].HeadLength == 4
    p = arrows[1].Position
    @test p[1] + im * p[2] ≈ exp((-0.2 + 3im) * 6)
    @test abs(p[3] + im * p[4]) ≈ 0.001
    A = [exp((-0.1 + 1im) * tt) exp((-0.2 + 1im) * tt)]
    ax = arrowplot(A, "multi", 3)
    @test count(x -> x.Type == "arrowshape", ax.children) == 6

    # ---- movie, sound ----
    F = Chebfun.cheb2quasi(chebfun(x -> [sin(x), sin(2x), sin(3x)]))
    M = movie(F, [0.1, 0.2, 0.3], "ylim", [-1.1, 1.1], "linewidth", 2)
    @test length(M) == 3 && M[2].props.Title == "Time = 0.200"
    @test get(M[1], "ylim") == [-1.1, 1.1] && M[1].output[1][1].LineWidth == 2
    M = movie(F, "timefmt", "Frequency = %2i")
    @test M[3].props.Title == "Frequency =  3"
    y, Fs = sound(chebfun(sin, [0, 0.01]))
    @test Fs == 8192 && length(y) == 81 && y ≈ sin.(Chebfun.linspace(0, 0.01, 81))
    @test_throws ChebfunError sound(far1)

    # ---- phaseplot ----
    ax = phaseplot(z -> z^2)
    h = ax.output[1]
    @test size(h.CData) == (500, 500) && ax.props.View == [0.0, 90.0]
    @test size(ax.props.Colormap) == (600, 3) && ax.props.CLim ≈ [-pi, pi]
    @test h.FaceAlpha == 0.8 && h.EdgeColor == "none"
    @test all(-pi .<= h.CData .<= pi)
    ax = phaseplot(z -> z, [-2, 2, -1, 1], "classic", "caxis", [0, 2pi])
    @test ax.props.CLim ≈ [0, 2pi] && ax.output[1].FaceAlpha == 1
    @test_throws ChebfunError phaseplot(z -> z, "bogus")

    # ---- logos, scribble2, chebsnake ----
    ax = cheblogo()
    @test count(x -> x.Type == "text", ax.children) == 7 && ax.props.Visible == "off"
    lg = cheblogo(nargout = 1)
    @test lg isa ChebFun && Chebfun.domain(lg)[[1, end]] == [-1, 0.957]
    ax = cheb2logo()
    @test count(x -> x.Type == "surface", ax.children) == 1
    @test count(x -> x.Type == "line", ax.children) == 4
    S = ChebfunPlotsExt._scribble2_bitmap("HAPPY BIRTHDAY LNT!")   # (= MATLAB's bitmap)
    @test size(S) == (68, 309) && sum(S) == 780
    @test_throws ChebfunError ChebfunPlotsExt._scribble2_bitmap("A.")
    @test ChebfunPlotsExt._chebsnake_fhweights(6, 2) == [1, -3, 4, -4, 4, -3, 1]
    snake = ChebfunPlotsExt._chebsnake_snake([0, 0.1, 0.2 + 0.1im, 0.3], 1)
    @test abs(snake(-1)) < 1e-14 && snake(1) ≈ 0.3
    @test_throws ChebfunError chebsnake()
    @test_throws ChebfunError chebsnake2()
    # cylinder: the surface of revolution as a CHEBFUN2V.
    r = chebfun(x -> 2 + sin(x), [0, 1])
    F = cylinder(r)
    @test F isa Chebfun.ChebFun2v
    X, Y, Z = cylinder(r; nargout = 3)
    @test X(0.5, 0.3) ≈ (2 + sin(0.5)) * sin(0.3) && Z(0.5, 0.3) ≈ 0.5
    @test cylinder(r; nargout = 0) isa ChebAxes

    # ---- Recipes ----
    sr = _series(chebfun(sin, [-1, 0, 1]))
    @test all(rd -> haskey(rd.plotattributes, :seriestype), sr)
    @test count(rd -> rd.plotattributes[:primary] == true, sr) == 1
    @test sr[1].plotattributes[:primary] == true   # the group starts with its primary
    @test sr[1].plotattributes[:xlims] == (-1.0, 1.0)
    sr = _series(far1, "-o")
    @test count(rd -> rd.plotattributes[:primary] == true, sr) == 3
    @test any(rd -> rd.plotattributes[:seriestype] == :scatter &&
                    rd.plotattributes[:markershape] == :circle, sr)
    # Plots keyword attributes override the recipe defaults:
    sr = _series(chebfun(sin), "r", linewidth = 7)
    @test all(rd -> rd.plotattributes[:linewidth] == 7, sr)
    @test all(rd -> rd.plotattributes[:seriescolor] == "#ff0000", sr)
    # Lower-level objects, plotcoeffs, surfaces, patches, arrows:
    @test !isempty(_series(f.funs[1].onefun))
    @test !isempty(_series(f.funs[1]))
    sr = _series(plotcoeffs(f))
    @test sr[1].plotattributes[:yscale] == :log10
    sr = _series(surf(far1))
    @test any(rd -> rd.plotattributes[:seriestype] == :surface, sr)
    sr = _series(waterfall(far1))
    @test any(rd -> rd.plotattributes[:seriestype] == :path3d, sr)
    sr = _series(phaseplot(z -> z))
    @test sr[1].plotattributes[:seriestype] == :heatmap
    sr = _series(fill(chebfun(cos, [0, 2pi]), chebfun(sin, [0, 2pi]), "r"))
    @test sr[1].plotattributes[:seriestype] == :shape
    sr = _series(arrowplot(exp((-0.2 + 3im) * tt)))
    @test any(rd -> get(rd.plotattributes, :arrow, false) == true, sr)
    sr = _series(cheblogo())
    @test length(sr[1].plotattributes[:annotations]) == 7
end
