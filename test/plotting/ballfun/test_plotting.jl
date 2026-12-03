using Chebfun, Test
include("../setup.jl")

@testset "ballfun plotting" begin
    f = ballfun((x, y, z) -> x + 2y + 3z)
    for args in ((), ("WedgeAz",), ("WedgePol",))
        ax = Chebfun.plot(ChebAxes(), f, args...)
        @test length(ax.children) == (args == ("WedgeAz",) ? 3 : 5)
        @test ax.props.XLim == ax.props.YLim == ax.props.ZLim == [-1, 1]
        @test !ishold(ax)
        @test all(h -> isapprox(h.CData, h.XData + 2h.YData + 3h.ZData), ax.children)
    end
    ax = hold(ChebAxes(), true)
    surf(ax, f, "WedgeAz")
    slice(ax, f)
    @test length(ax.children) == 8
    @test ishold(ax)
    @test all(h -> isapprox(h.CData, h.XData + 2h.YData + 3h.ZData), ax.children)

    axs = plotcoeffs(ChebAxes(), ballfun((x, y, z) -> 1 + x))
    @test [ax.props.Title for ax in axs] == ["Cols (r)", "Rows (lambda)", "Tubes (theta)"]
    @test get(axs[1], "ylim") == get(axs[2], "ylim") == get(axs[3], "ylim")
end

@testset "complex ballfun plots" begin
    f = ballfun((x, y, z) -> x + im*y)
    for mode in ("WedgeAz", "WedgePol")
        @test_logs (:warn, r"CHEBFUN:BALLFUN:plot:isReal") begin
            @test_throws Chebfun.ChebfunError("MATLAB:surfchk:ComplexData",
                "X, Y, Z, and C cannot be complex.") Chebfun.plot(ChebAxes(), f, mode)
        end
    end
    for (draw, warning) in ((Chebfun.plot, r"CHEBFUN:BALLFUN:plot:isReal"),
                            (slice, r"CHEBFUN:BALLFUN:slice:isReal"))
        ax = @test_logs (:warn, warning) draw(ChebAxes(), f)
        @test all(h -> isreal(h.CData) && maximum(abs, h.CData - h.XData) < 10eps(),
                  ax.children)
    end
end
