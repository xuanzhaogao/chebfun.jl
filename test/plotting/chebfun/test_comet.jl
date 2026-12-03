# Port of tests/chebfun/test_comet.m.  (MATLAB animates the comet; the data
# function records the final state of the animation.)
using Chebfun, Test
include("../setup.jl")
using .ChebfunPlotsExt: RecipesBase

@testset "chebfun/comet" begin
    # Real scalar functions.
    fsr1 = chebfun(sin, [-1, 0, 1])
    fsr2 = chebfun(cos, [-1, 0.5, 1])

    doesNotCrash(fn) = try
        RecipesBase.apply_recipe(Dict{Symbol,Any}(), fn())
        true
    catch
        false
    end

    # Check COMET and COMET3.
    pass = [doesNotCrash(() -> comet(fsr1)), doesNotCrash(() -> comet(fsr1, fsr2))]
    @test all(pass)

    # The final state: head at the end of the curve, body, and the whole curve.
    ax = comet(fsr1, fsr2)
    head, body, tail = ax.output[1]
    data = Chebfun.plotData(fsr1, fsr2)
    @test head.Marker == "o" && head.XData == [data.xLine[end]] && head.YData == [data.yLine[end]]
    @test isequal(tail.XData, vec(data.xLine)) && isequal(tail.YData, vec(data.yLine))
    @test tail.Type == "animatedline"
    @test ax.props.XLimMode == "manual" && ax.props.YLimMode == "manual"
end
