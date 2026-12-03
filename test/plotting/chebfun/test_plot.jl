# Port of tests/chebfun/test_plot.m.
#
# MATLAB only checks that the plotting functions do not crash.  Here each call
# runs the data function (`Chebfun.plot`, `plot3`, `surf`, ...: what MATLAB
# draws, recorded in a ChebAxes) and the RecipesBase recipe that turns it into
# Plots series; a few properties of the plotted data are checked as well (the
# data agree with MATLAB R2025a, see NOTES-plotting.md).
using Chebfun, Test, LinearAlgebra
include("../setup.jl")
using .ChebfunPlotsExt: RecipesBase
using Chebfun: ChebAxes

# The Plots series of a recipe call (following the ChebFun -> ChebAxes chain).
function _recipe_series(obj, args...; kw...)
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

function _doesNotCrash(fn)
    try
        r = fn()
        if r isa ChebAxes
            _recipe_series(r)
        end
        return true
    catch
        return false
    end
end

@testset "chebfun/plot" begin
    # Real scalar functions.
    fsr1 = chebfun(sin, [-1, 0, 1])
    fsr2 = chebfun(cos, [-1, 0.5, 1])
    fsr3 = chebfun(exp, [-1, -0.5, 1])

    # Real array-valued functions.
    far1 = chebfun(x -> [sin(x), cos(x), exp(x)], [-1, 0, 1])
    far2 = chebfun(x -> [sin(x), 2 * cos(x), 3 * exp(x)], [-1, -0.5, 1])
    far3 = chebfun(x -> [3 * sin(x), 2 * cos(x), exp(x)], [-1, 0.5, 1])

    # Real quasimatrices.
    fqr1 = Chebfun.cheb2quasi(far1)
    fqr2 = Chebfun.cheb2quasi(far2)
    fqr3 = Chebfun.cheb2quasi(far3)

    # Complex functions.
    fsc = chebfun(x -> exp(im * x), [-1, 0, 1])
    fac = chebfun(x -> [exp(im * x), 2 * exp(im * x), 3 * exp(im * x)], [-1, 0.5, 1])
    fqc = Chebfun.cheb2quasi(fac)

    # Singular functions.
    fsing = chebfun(x -> 1 / x, [-1, 0, 1], "exps", [0, -1, -1, 0])

    # Function with a discontinuity.
    fdc = chebfun([sin, exp], [-1, 0, 1])

    # Functions on unbounded domains.
    fub1 = chebfun(x -> exp(-x^2) * sin(2 * pi * x), [0, Inf])
    fub2 = chebfun(x -> exp(-x^2) * cos(2 * pi * x), [0, Inf])
    fub3 = chebfun(x -> exp(-x^2) * x, [0, Inf])

    # Function with delta functions.
    x = chebfun(x -> x)
    fdel = Chebfun.dirac(x) - Chebfun.dirac(x - 0.5) + Chebfun.dirac(x + 0.5)

    plot = Chebfun.plot
    pass = falses(53)

    # Plots of real scalar functions.
    pass[1] = _doesNotCrash(() -> plot(fsr1))
    pass[2] = _doesNotCrash(() -> plot(fsr1, fsr2))
    pass[3] = _doesNotCrash(() -> plot3(fsr1, fsr2, fsr3))

    # Plots of real array-valued functions.
    pass[4] = _doesNotCrash(() -> plot(far1))
    pass[5] = _doesNotCrash(() -> plot(far1, far2))
    pass[6] = _doesNotCrash(() -> plot3(far1, far2, far3))

    # Plots of real quasimatrices.
    pass[7] = _doesNotCrash(() -> plot(fqr1))
    pass[8] = _doesNotCrash(() -> plot(fqr1, fqr2))
    pass[9] = _doesNotCrash(() -> plot3(fqr1, fqr2, fqr3))

    # Plots which mix array-valued functions and quasimatrices.
    pass[10] = _doesNotCrash(() -> plot(far1, fqr2))
    pass[11] = _doesNotCrash(() -> plot(fqr1, far2))

    pass[12] = _doesNotCrash(() -> plot3(far1, far2, fqr3))
    pass[13] = _doesNotCrash(() -> plot3(far1, fqr2, far3))
    pass[14] = _doesNotCrash(() -> plot3(fqr1, far2, far3))
    pass[15] = _doesNotCrash(() -> plot3(fqr1, fqr2, far3))
    pass[16] = _doesNotCrash(() -> plot3(fqr1, far2, fqr3))
    pass[17] = _doesNotCrash(() -> plot3(far1, fqr2, fqr3))

    # Plots of quasimatrices against scalar functions.
    pass[18] = _doesNotCrash(() -> plot(fsr1, fqr2))
    pass[19] = _doesNotCrash(() -> plot(fqr1, fsr2))
    pass[20] = _doesNotCrash(() -> plot(fsr1, far2))
    pass[21] = _doesNotCrash(() -> plot(far1, fsr2))

    # Plots of complex functions.
    pass[22] = _doesNotCrash(() -> plot(fsc))
    pass[23] = _doesNotCrash(() -> plot(fac))
    pass[24] = _doesNotCrash(() -> plot(fqc))

    # Check plot of a singular function.
    pass[25] = _doesNotCrash(() -> plot(fsing))

    # Plots of functions on unbounded domains.
    pass[26] = _doesNotCrash(() -> plot(fub1))
    pass[27] = _doesNotCrash(() -> plot(fub1, fub2))
    pass[28] = _doesNotCrash(() -> plot3(fub1, fub2, fub3))

    # Check plot flags and other options.
    pass[29] = _doesNotCrash(() -> plot(fsr1, "numpts", 100))
    pass[30] = _doesNotCrash(() -> plot(fsr2, "interval", [-0.5, 0.5]))
    pass[31] = _doesNotCrash(() -> plot(fsr2, [-0.5, 0.5]))
    pass[32] = _doesNotCrash(() -> plot(fdc, "jumpline", "r-"))
    pass[33] = _doesNotCrash(() -> plot(fdc, "jumpline", "none"))
    pass[34] = _doesNotCrash(() -> plot(fdc, "jumpline", ["LineStyle", "--"]))
    pass[35] = _doesNotCrash(() -> plot3(fdc, fsr1, fsr2, "jumpline", "r-"))
    pass[36] = _doesNotCrash(() -> plot(fdel, "r"))
    pass[37] = _doesNotCrash(() -> plot(fdel, "deltaline", "--ro"))
    pass[38] = _doesNotCrash(() -> plot(x, fdel))
    pass[39] = _doesNotCrash(() -> plot(fqr1, "linewidth", 2))

    # Check plotting discrete data alongside CHEBFUN objects
    xx = Chebfun.linspace(-1, 1, 10)
    pass[40] = _doesNotCrash(() -> plot(far1, "b", far2, "r", xx, far1(xx), "om", xx,
                                        far3(xx), "-ok"))

    # Check SURF, SURFACE, SURFC, and MESH.
    pass[41] = _doesNotCrash(() -> surf(far1))
    pass[42] = _doesNotCrash(() -> surf(fqr1))
    # (SURFACE is a wrapper for SURF, so we don't need to be so thorough.)
    pass[43] = _doesNotCrash(() -> Chebfun.surface(fqr1))
    pass[44] = _doesNotCrash(() -> surfc(far1))
    pass[45] = _doesNotCrash(() -> surfc(fqr1))
    pass[46] = _doesNotCrash(() -> Chebfun.mesh(far1))
    pass[47] = _doesNotCrash(() -> Chebfun.mesh(fqr1))

    # Test abbreviated plot styles.
    pass[48] = _doesNotCrash(() -> plot(fsr1, "linew", 15))
    pass[49] = _doesNotCrash(() -> plot(fsr1, "lines", "--"))
    pass[50] = _doesNotCrash(() -> plot(fsr1, "markers", 10))

    # Test plot of a complex constant:
    pass[51] = _doesNotCrash(() -> plot(chebfun(im)))

    # Test plotting doubles alongside CHEBFUN objects
    fh = exp
    xr = collect(Chebfun.linspace(-1, 1, 5)')
    fx = fh.(xr)
    fc = chebfun(fh)
    pass[52] = _doesNotCrash(() -> plot(fc, "b", xr, fx, "or"))
    pass[53] = _doesNotCrash(() -> plot(xr, fx, "or", fc))

    @test all(pass)
    for k in findall(!, pass)
        @info "test_plot: pass[$k] failed"
    end

    # ---- Checks of the plotted data (what MATLAB draws). ----
    ax = plot(fsr1)
    h1, h2, h3, h4, hd = ax.output
    @test (length(h1), length(h2), length(h3), length(h4), length(hd)) == (1, 1, 1, 0, 1)
    # Line data: a leading NaN and a NaN between the two pieces.
    @test isnan(h1[1].XData[1]) && count(isnan, h1[1].XData) == 2
    @test h1[1].XData[2] == -1 && h1[1].XData[end] == 1
    @test norm(filter(!isnan, h1[1].YData) - sin.(filter(!isnan, h1[1].XData)), Inf) < 1e-14
    # Points are invisible unless a marker is given; jumps are dotted.
    @test h2[1].LineStyle == "none" && h2[1].Marker == "none"
    @test h3[1].LineStyle == ":"
    @test hd[1].HandleVisibility == "on" && all(isnan, hd[1].XData)
    @test get(ax, "xlim") == [-1.0, 1.0] && ax.props.XLimMode == "manual"
    @test ax.props.YLimMode == "auto"

    # Markers at the Chebyshev points, MATLAB colours and line widths:
    ax = plot(far1, "-o", "LineWidth", 2)
    h1, h2 = ax.output
    @test length(h1) == 3 && all(h -> h.LineWidth == 2, h1)
    @test all(h -> h.Marker == "o" && h.LineStyle == "none", h2)
    @test h1[2].Color == [0.866, 0.329, 0.0] && h2[2].Color == h1[2].Color
    @test length(filter(!isnan, h2[1].XData)) == length(far1.funs[1]) + length(far1.funs[2])

    # Complex functions are plotted as imag against real:
    ax = plot(fsc)
    h1 = ax.output[1][1]
    @test norm(filter(!isnan, h1.XData) .^ 2 .+ filter(!isnan, h1.YData) .^ 2 .- 1, Inf) < 1e-13

    # Delta functions: vertical lines from the function to the magnitude.
    ax = plot(fdel, "r")
    h4 = ax.output[4]
    @test length(h4) == 1
    @test isequal(h4[1].XData, [-0.5, -0.5, NaN, 0, 0, NaN, 0.5, 0.5, NaN])
    @test isequal(h4[1].YData, [0, 1, NaN, 0, 1, NaN, 0, -1, NaN])

    # 'interval' evaluates on 2000 points per piece.
    ax = plot(fsr2, "interval", [-0.5, 0.5])
    @test get(ax, "xlim") == [-0.5, 0.5]
    @test ax.output[2][1].Marker == "none"

    # The recipe gives one legend entry (primary series) per column.
    series = _recipe_series(far1, "r--", label = "f")
    @test count(rd -> get(rd.plotattributes, :primary, true) == true, series) == 3
    @test all(rd -> rd.plotattributes[:seriescolor] == "#ff0000" ||
                     !haskey(rd.plotattributes, :seriescolor), series)
end
