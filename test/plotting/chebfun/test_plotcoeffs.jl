# Port of tests/chebfun/test_plotcoeffs.m (MATLAB checks that the calls do not
# crash; here the data function and the recipe run, and the plotted
# coefficients are checked).
using Chebfun, Test, LinearAlgebra
include("../setup.jl")
using .ChebfunPlotsExt: RecipesBase
using Chebfun: ChebAxes

function _pc_doesNotCrash(fn)
    try
        ax = fn()
        RecipesBase.apply_recipe(Dict{Symbol,Any}(), ax)
        return true
    catch
        return false
    end
end

@testset "chebfun/plotcoeffs" begin
    f = chebfun(sin)
    g = chebfun([sin, exp], [-1, 0, 1])
    F = chebfun(x -> [sin(x), cos(x), exp(x)])
    G = chebfun(x -> [sin(x), cos(x), exp(x)], [-1, 0, 1])
    Q = Chebfun.cheb2quasi(F)

    pass = falses(11)
    pass[1] = _pc_doesNotCrash(() -> plotcoeffs(f))
    pass[2] = _pc_doesNotCrash(() -> plotcoeffs(g))
    pass[3] = _pc_doesNotCrash(() -> plotcoeffs(F))
    pass[4] = _pc_doesNotCrash(() -> plotcoeffs(G))
    pass[5] = _pc_doesNotCrash(() -> plotcoeffs(Q))

    # Check plot flags and other options.
    pass[6] = _pc_doesNotCrash(() -> plotcoeffs(g, "loglog"))
    pass[7] = _pc_doesNotCrash(() -> plotcoeffs(g, ".--"))

    # Check behavior with trigtech.
    ft = chebfun(x -> sin(pi * x), "trig")
    Ft = chebfun(x -> [sin(pi * x), cos(pi * x)], "trig")
    pass[8] = _pc_doesNotCrash(() -> plotcoeffs(ft))
    pass[9] = _pc_doesNotCrash(() -> plotcoeffs(Ft))
    pass[10] = _pc_doesNotCrash(() -> plotcoeffs(ft, "loglog"))
    pass[11] = _pc_doesNotCrash(() -> plotcoeffs(ft, ".--"))

    @test all(pass)

    # ---- Checks of the plotted data. ----
    ax = plotcoeffs(f)
    h = ax.output[1]
    @test length(h) == 1
    @test h[1].XData == collect(0.0:length(f)-1)
    @test h[1].YData == vec(abs.(Chebfun.chebcoeffs(f)))
    @test h[1].Marker == "." && h[1].LineStyle == "none"
    @test h[1].MarkerSize == 2.5 + 50 / sqrt(length(f) + 8)
    @test ax.props.YScale == "log" && ax.props.XGrid == "on"
    @test ax.props.Title == "Chebyshev coefficients"
    @test get(ax, "xlim") == [0.0, length(f)]

    # One curve per fun and column, coloured by column:
    ax = plotcoeffs(G)
    h = ax.output[1]
    @test length(h) == 6
    @test h[1].Color == h[2].Color && h[1].Color != h[3].Color

    # Loglog scale and a LineSpec:
    ax = plotcoeffs(g, "loglog")
    @test ax.props.XScale == "log"
    ax = plotcoeffs(g, ".--")
    @test all(x -> x.LineStyle == "--" && x.Marker == ".", ax.output[1])

    # Fourier coefficients against the wave number:
    ax = plotcoeffs(ft)
    h = ax.output[1][1]
    n = length(ft)
    @test h.XData ≈ collect(-(n - 1) / 2:(n - 1) / 2) .* pi
    @test ax.props.Title == "Fourier coefficients"
end
