# Port of tests/diskfun/test_contour3.m
using Chebfun, Test
include("../setup.jl")
using Chebfun: _sa_meshgrid as meshgrid, contour, contourf
@testset "diskfun/contour3" begin
    f = diskfun((x, y) -> cos(cos(4 * x)^2 + sin(5 * y)^2))
    x = collect(-pi:0.1:pi)
    y = collect(-1:0.1:1)
    xx, yy = meshgrid(x, y)
    @test all(ax -> ax isa ChebAxes,
              (contour3(f), contour3(f, 5), contour3(f, [0.4, 0.4]),
               contour3(f, "numpts", 100), contour3(f, "pivots", "r.-"),
               contour3(xx, yy, f)))
    f = diskfun((x, y) -> x)
    @test size(only(contour3(f, "numpts", 35).output).ZData) == (35, 35)
    for draw in (contour, contour3)
        ax = draw(f, "numpts", 35, "pivots", "r.-")
        @test size(only(ax.output).ZData) == (200, 200)
        @test any(h -> h.Type == "line" && h.Marker == ".", ax.children)
        @test !ishold(ax)
    end
    for draw in (contour, contourf, contour3)
        # R2025a automatic levels and number of vertices per contour segment.
        C, h = draw(f; nargout = 2)
        @test h.LevelList == 0.2 .* collect(-5:4)
        @test size(C) == (2, 2632)
        counts = [61, 61, 110, 110, 157, 157, 204, 204, 497, 406, 314, 218, 120]
        headers = cumsum([1; (counts .+ 1)[1:end-1]])
        if size(C) == (2, 2632)
            @test C[2, headers] == counts
            for (k, n) in zip(headers, counts)
                @test maximum(abs, C[1, k+1:k+n] .- C[1, k]) < 10eps()
            end
            k = headers[9]
            @test collect(extrema(C[2, k+1:k+counts[9]])) ≈ [-0.9999065397119227, 0.9999065397119227]
        end

        ax = ChebAxes()
        C, h = draw(ax, f, [0.3, 0.3]; nargout = 2)
        @test ax.output === (C, h) && h in ax.children
        @test size(C) == (2, 361)
        @test C[:, 1] == [0.3, 360]
        @test maximum(abs, C[1, 2:end] .- 0.3) < 10eps()
        @test collect(extrema(C[2, 2:end])) ≈ [-0.9538136559892407, 0.9538136559892407]
        C, h = draw(xx, yy, f, [0.3, 0.3]; nargout = 2)
        @test !isempty(C) && h.LevelList == [0.3]
    end
end
