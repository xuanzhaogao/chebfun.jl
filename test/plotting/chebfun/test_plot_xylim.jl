# Port of tests/chebfun/test_plot_xylim.m.
#
# MATLAB plots into the current axes (gca) and toggles `hold`; here one
# ChebAxes `ax` plays the role of gca (`Chebfun.plot(ax, ...)`, `hold(ax, ...)`),
# and `get(ax, "xlim")`, `get(ax, "ylimmode")` mirror MATLAB's get(gca, ...).
# (Limits in 'auto' mode are the tight data range; MATLAB R2025a uses
# 'tickaligned' limits.  The checks below that use auto limits hold for both.)
using Chebfun, Test, LinearAlgebra
include("../setup.jl")

@testset "chebfun/plot_xylim" begin
    tol = 1e-4
    plot = Chebfun.plot
    ax = ChebAxes()

    ## Finite functions on unbounded domains
    dom1 = [0, pi]
    pass1 = Bool[]
    x = chebfun(x -> x, dom1)
    plot(ax, x)
    push!(pass1, norm(dom1 - get(ax, "xlim")) < tol)

    plot(ax, 0.62 * sin(x))
    yl = get(ax, "ylim")
    # (The MATLAB test does not check yl here; see the comment in test_plot_xylim.m.)

    plot(ax, 0.62 * [sin(x) 0 * x -sin(x)])
    yl = get(ax, "ylim")
    push!(pass1, get(ax, "ylimmode") == "auto")

    plot(ax, sin(x))
    hold(ax, true)
    plot(ax, -sin(x))
    push!(pass1, get(ax, "ylimmode") == "auto")
    hold(ax, false)

    plot(ax, 0.62 * sin(x))
    hold(ax, true)
    plot(ax, -0.62 * sin(x))
    yl = get(ax, "ylim")
    push!(pass1, get(ax, "ylimmode") == "auto")
    hold(ax, false)

    ## Unbounded functions
    dom2 = [-Inf, 0]
    pass2 = Bool[]
    f = chebfun(exp, dom2)
    plot(ax, f)
    push!(pass2, get(ax, "xlimmode") == "manual")
    push!(pass2, get(ax, "ylimmode") == "auto")
    xl = get(ax, "xlim")
    push!(pass2, norm(xl - [-10, 0]) < tol)

    g = chebfun(x -> -0.62 * exp(x), dom2)
    plot(ax, g)
    push!(pass2, get(ax, "ylimmode") == "auto")
    yl = get(ax, "ylim")
    push!(pass2, norm(yl[1] - 0.62) > 0.05)

    dom3 = [-20, 20]
    h = chebfun(cos, dom3)
    hold(ax, true)
    plot(ax, h, "r")
    xl = get(ax, "xlim")
    push!(pass2, norm(xl - dom3) < tol)
    hold(ax, false)

    plot(ax, h, "g")
    hold(ax, true)
    plot(ax, g)
    xl = get(ax, "xlim")
    push!(pass2, norm(xl - dom3) < tol)
    hold(ax, false)

    dom4 = [-2, 2]
    h = chebfun(cos, dom4)
    plot(ax, g)
    hold(ax, true)
    plot(ax, h, "r")
    xl = get(ax, "xlim")
    push!(pass2, norm(xl - [-10, 2]) < tol)
    hold(ax, false)

    plot(ax, h, "g")
    hold(ax, true)
    plot(ax, g)
    xl = get(ax, "xlim")
    push!(pass2, norm(xl - [-10, 2]) < tol)
    hold(ax, false)

    ## Functions that blow-up
    pass3 = Bool[]
    f1 = 11.3 * sin(x)
    f2 = 1 ./ x

    plot(ax, f2)
    push!(pass3, get(ax, "xlimmode") == "manual")
    push!(pass3, get(ax, "ylimmode") == "manual")
    xl = get(ax, "xlim")
    yl = get(ax, "ylim")
    # Check that we obtain reasonable ylimits
    push!(pass3, norm(yl[1] - 1 / xl[2]) < tol && yl[2] < 10)
    hold(ax, true)
    plot(ax, f1, "r")
    # Check that we obtain reasonable ylimits
    yl = get(ax, "ylim")
    push!(pass3, norm(yl[1]) < tol && yl[2] > 10)
    hold(ax, false)

    # Do the plotting in reverse order
    plot(ax, f1, "g")
    ylOld = get(ax, "ylim")
    hold(ax, true)
    plot(ax, f2)
    # Check that we obtain reasonable ylimits
    ylNew = get(ax, "ylim")
    push!(pass3, norm(ylOld[1] - ylNew[1]) < tol && ylNew[2] > 10)
    hold(ax, false)

    # Check x-lim and y-lim symmetry of x:
    f = chebfun(x -> x, [-Inf, Inf])
    plot(ax, f)
    xl = get(ax, "xlim")
    yl = get(ax, "ylim")
    push!(pass3, abs(sum(xl)) < 1e-10 && abs(sum(yl)) < 1e-10)

    pass = [pass1; pass2; pass3]
    @test all(pass)
    for k in findall(!, pass)
        @info "test_plot_xylim: pass[$k] failed"
    end
end
