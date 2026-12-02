using Chebfun, Test

@testset "ballfun plotting" begin
    f = ballfun((x, y, z) -> x + 2y + 3z)
    for args in ((), ("WedgeAz",), ("WedgePol",))
        ax = Chebfun.plot(f, args...)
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

    axs = plotcoeffs(ballfun((x, y, z) -> 1 + x))
    @test [ax.props.Title for ax in axs] == ["Cols (r)", "Rows (lambda)", "Tubes (theta)"]
    @test get(axs[1], "ylim") == get(axs[2], "ylim") == get(axs[3], "ylim")
end

@testset "ballfun surface colors" begin
    ax0, ax2 = (Chebfun.plot(ballfun(value), "WedgeAz") for value in (0, 2))
    for ax in (ax0, ax2)
        Chebfun._axset!(ax, "CLim", [0, 3])
        ax.props.Colormap = [0 0 1; 1 0 0]
    end
    for (s0, s2) in zip(Chebfun._plots_allseries(ax0), Chebfun._plots_allseries(ax2))
        d0, f0, xyz0 = s0
        d2, f2, xyz2 = s2
        @test xyz0 == xyz2
        @test f0[:seriestype] == f2[:seriestype] == :mesh3d
        @test d0[:fillcolor] != d2[:fillcolor]
    end
end
