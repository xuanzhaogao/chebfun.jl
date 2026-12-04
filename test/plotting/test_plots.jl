# Tests of the plotting data functions not covered by the ported MATLAB tests
# (tech-level plots, fill, spy, plotregion, arrowplot, movie,
# phaseplot, logos, scribble2, chebsnake helpers) and their Makie rendering.
# The data checks below use MATLAB R2025a as a reference.
using Chebfun, Test, LinearAlgebra
include("setup.jl")
using Chebfun: ChebAxes, plotData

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
    ax = Chebfun.plot(ChebAxes(), t)
    h1, h2 = ax.output
    @test h2[1].Marker == "o" && h2[1].LineStyle == "none"   # 'o' when length < 257
    @test h2[1].XData == Chebfun.chebpts(length(t))
    @test h2[1].Color != h1[1].Color                          # (no ColorOrderIndex reset)
    ax = Chebfun.plot(ChebAxes(), t, "r--x")
    @test ax.output[2][1].Marker == "x" && ax.output[1][1].LineStyle == "--"
    ax = Chebfun.plot(ChebAxes(), f.funs[1])
    @test get(ax, "xlim") == [-1, 1] && ax.props.YLimMode == "manual"
    s = chebfun(x -> 1 / (1 + x), "exps", [-1, 0])
    ax = Chebfun.plot(ChebAxes(), s.funs[1].onefun)
    @test get(ax, "ylim") == [-10, 10]
    ax = plot3(ChebAxes(), t, t, t)
    @test !isempty(ax.output[1][1].ZData)
    xd = chebfun(x -> x)
    fd = xd + Chebfun.dirac(xd) + 2 * Chebfun.dirac(xd - 0.5)
    ax = Chebfun.plot(ChebAxes(), fd.funs[1])
    @test length(ax.children) == 2 + 2 * 2
    @test ax.children[5].YData == [0, 2] && ax.children[6].Marker == "^"
    # (As in MATLAB, @classicfun/plot of a constant sets equal y-limits: an error.)
    @test_throws ChebfunError Chebfun.plot(ChebAxes(), (Chebfun.dirac(xd)).funs[1])
    ax = plotcoeffs(ChebAxes(), fd.funs[1])
    @test ax.props.Title == "Chebyshev coefficients"
    @test_throws ChebfunError plotcoeffs(ChebAxes(), f, "b", f, "r")

    # chebpolyplot (deprecated) = plotcoeffs:
    Chebfun.warning_off("CHEBFUN:chebpolyplot:deprecated")
    @test chebpolyplot(ChebAxes(), f).output[1][1].YData == plotcoeffs(ChebAxes(), f).output[1][1].YData

    # ---- surf, surfc, mesh ----
    ax = surf(ChebAxes(), far1, [0, 1, 3])
    h = ax.output[1]
    @test h.Type == "surface" && size(h.ZData) == (3, 1004)
    @test h.YData[:, 1] == [0, 1, 3] && h.FaceColor == "interp" && h.EdgeColor == "none"
    @test ax.props.View == [-37.5, 30.0]
    ax = surfc(ChebAxes(), fqr1)
    @test [x.Type for x in ax.output[1]] == ["surface", "contour"]
    ax = Chebfun.mesh(ChebAxes(), far1)
    @test ax.output[1].FaceColor == [1.0, 1.0, 1.0] && ax.output[1].EdgeColor == "flat"
    @test size(ax.output[1].ZData, 2) == length(plotData(far1).xPoints)
    # One column: SURF is a WATERFALL.
    @test length(surf(ChebAxes(), f).output[1]) == 2
    @test_throws ChebfunError surf(ChebAxes(), fqr1, [1, 2])

    # ---- fill ----
    fcircle = chebfun(cos, [0, 2pi])
    gcircle = chebfun(sin, [0, 2pi])
    ax = fill(ChebAxes(), fcircle, gcircle, "r")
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
    for (fillfn, args, i) in ((Chebfun.fillplot, (numeric..., curve...), 1),
                              (Base.fill, (curve..., numeric...), 2))
        @test begin
            patches = fillfn(ChebAxes(), args...).output[1]
            length(patches) == 2 && all(p -> p.Type == "patch", patches) &&
                patches[i].FaceColor == [0.0, 0.0, 1.0] &&
                patches[i].XData == vec(numeric[1]) && patches[i].YData == vec(numeric[2]) &&
                patches[3-i].FaceColor == [1.0, 0.0, 0.0]
        end
    end

    second_numeric = ([4 5 6], [2 4 2], "g")
    @test begin
        patches = Chebfun.fillplot(ChebAxes(), numeric..., second_numeric..., curve...).output[1]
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
    ax = Chebfun.spy(ChebAxes(), far1)
    @test length(ax.children) == 3 && ax.props.YDir == "reverse"
    @test get(ax, "xlim") == [0, 4] && ax.props.XTick == [1, 2, 3]
    @test isequal(ax.children[1].YData, [-1, -0.02, NaN, 0.02, 1])
    ax = Chebfun.spy(ChebAxes(), fqr1, "ro")
    @test length(ax.children) == 4            # 3 lines, and the root of sin

    # ---- plotregion ----
    u = chebfun([sin, cos, exp], [-2, -1, 0, 1])
    ax = plotregion(ChebAxes(), u)
    h = ax.output[1]
    @test length(h) == 4 && h[end].Marker == "+" && h[end].XData == [-2, -1, 0, 1]
    @test ax.props.Legend == ["1", "2", "3"]
    ax = plotregion(ChebAxes(), u, 1e-10, [1, 3], "numpts", 50, "legends", 0)
    @test length(ax.output[1]) == 3 && length(ax.output[1][1].XData) == 50
    @test ax.props.Legend === nothing
    Chebfun.warning_off("CHEBFUN:CHEBFUN:chebellipseplot:deprecated")
    @test length(chebellipseplot(ChebAxes(), u).output[1]) == 4
    @test_throws ChebfunError plotregion(ChebAxes(), far1)

    # ---- arrowplot ----
    tt = chebfun(t -> t, [0, 6])
    ax = arrowplot(ChebAxes(), exp((-0.2 + 3im) * tt), "markersize", 4)
    arrows = filter(x -> x.Type == "arrowshape", ax.children)
    @test length(arrows) == 1 && arrows[1].HeadLength == 4
    p = arrows[1].Position
    @test p[1] + im * p[2] ≈ exp((-0.2 + 3im) * 6)
    @test abs(p[3] + im * p[4]) ≈ 0.001
    A = [exp((-0.1 + 1im) * tt) exp((-0.2 + 1im) * tt)]
    ax = arrowplot(ChebAxes(), A, "multi", 3)
    @test count(x -> x.Type == "arrowshape", ax.children) == 6

    # ---- movie ----
    F = Chebfun.cheb2quasi(chebfun(x -> [sin(x), sin(2x), sin(3x)]))
    M = movie(ChebAxes(), F, [0.1, 0.2, 0.3], "ylim", [-1.1, 1.1], "linewidth", 2)
    @test length(M) == 3 && M[2].props.Title == "Time = 0.200"
    @test get(M[1], "ylim") == [-1.1, 1.1] && M[1].output[1][1].LineWidth == 2
    M = movie(ChebAxes(), F, "timefmt", "Frequency = %2i")
    @test M[3].props.Title == "Frequency =  3"

    # ---- phaseplot ----
    ax = phaseplot(ChebAxes(), z -> z^2)
    h = ax.output[1]
    @test size(h.CData) == (500, 500) && ax.props.View == [0.0, 90.0]
    @test size(ax.props.Colormap) == (600, 3) && ax.props.CLim ≈ [-pi, pi]
    @test h.FaceAlpha == 0.8 && h.EdgeColor == "none"
    @test all(-pi .<= h.CData .<= pi)
    ax = phaseplot(ChebAxes(), z -> z, [-2, 2, -1, 1], "classic", "caxis", [0, 2pi])
    @test ax.props.CLim ≈ [0, 2pi] && ax.output[1].FaceAlpha == 1
    @test_throws ChebfunError phaseplot(ChebAxes(), z -> z, "bogus")

    # ---- logos, scribble2, chebsnake ----
    ax = cheblogo()
    @test count(x -> x.Type == "text", ax.children) == 7 && ax.props.Visible == "off"
    ax = cheb2logo()
    @test count(x -> x.Type == "surface", ax.children) == 1
    @test count(x -> x.Type == "line", ax.children) == 4
    frames = scribble2("A", 2; nargout = 0)
    @test length(frames) == 2 && all(ax -> only(ax.children).Type == "contour", frames)
    @test frames[end].props.Title == "Rank = 2"
    @test CairoMakie.plot(frames) isa CairoMakie.Figure
    @test only(rendered_plots(CairoMakie.plot(last(frames)))) isa CairoMakie.Lines
    @test ChebfunMakieExt._chebsnake_fhweights(6, 2) == [1, -3, 4, -4, 4, -3, 1]
    snake = ChebfunMakieExt._chebsnake_snake([0, 0.1, 0.2 + 0.1im, 0.3], 1)
    @test abs(snake(-1)) < 1e-14 && snake(1) ≈ 0.3
    @test_throws ChebfunError chebsnake()
    @test_throws ChebfunError chebsnake2()
    # cylinder: the surface of revolution as a CHEBFUN2V.
    r = chebfun(x -> 2 + sin(x), [0, 1])
    F = cylinder(r)
    @test F isa Chebfun.ChebFun2v
    X, Y, Z = cylinder(r; nargout = 3)
    @test X(0.5, 0.3) ≈ (2 + sin(0.5)) * sin(0.3) && Z(0.5, 0.3) ≈ 0.5
    @test cylinder(r; nargout = 0) isa CairoMakie.Makie.FigureAxisPlot

    # Makie forwards styles to lines, markers and axes.
    fig = CairoMakie.plot(chebfun(sin, [-1, 0, 1]))
    @test all(p -> p isa CairoMakie.Lines, rendered_plots(fig))
    @test fig.axis.limits[][1] == (-1.0, 1.0)
    fig = CairoMakie.plot(far1, "-o")
    @test count(p -> p isa CairoMakie.Scatter && p.marker[] == CairoMakie.Makie.to_spritemarker(:circle), rendered_plots(fig)) == 3
    fig = CairoMakie.plot(f, "r"; linewidth = 7)
    @test all(p -> p.linewidth[] == 7 && p.color[] == CairoMakie.RGBAf(1, 0, 0, 1), rendered_plots(fig))
    @test !isempty(rendered_plots(CairoMakie.plot(f.funs[1].onefun)))
    @test !isempty(rendered_plots(CairoMakie.plot(f.funs[1])))
    @test plotcoeffs(f).axis.yscale[] === log10
    @test any(p -> p isa CairoMakie.Surface, rendered_plots(surf(far1)))
    @test any(p -> p isa CairoMakie.Lines, rendered_plots(waterfall(far1)))
    @test only(rendered_plots(phaseplot(z -> z))) isa CairoMakie.Heatmap
    colors = fill(0.4, 500, 500)
    phase = CairoMakie.plot(phaseplot(ChebAxes(), z -> z); color = colors, colorrange = (-1, 1))
    @test only(rendered_plots(phase))[3][] ≈ colors
    @test only(rendered_plots(fill(chebfun(cos, [0, 2pi]), chebfun(sin, [0, 2pi]), "r"))) isa CairoMakie.Poly
    @test any(p -> p isa CairoMakie.Arrows2D, rendered_plots(arrowplot(exp((-0.2 + 3im) * tt))))
    @test count(p -> p isa CairoMakie.Text, rendered_plots(CairoMakie.plot(cheblogo()))) == 7

    @testset "observable Chebfun" begin
        input = CairoMakie.Observable(chebfun(x -> x))
        fig = CairoMakie.plot(input)
        displayed_range() = extrema(last(p) for p in only(rendered_plots(fig))[1][] if isfinite(last(p)))
        @test displayed_range() == (-1, 1)
        input[] = chebfun(x -> 2x)
        @test displayed_range() == (-2, 2)
        input[] = chebfun(x -> [x, 2x])
        @test length(rendered_plots(fig)) == 2
        input[] = chebfun(x -> x)
        @test displayed_range() == (-1, 1)
    end
end
