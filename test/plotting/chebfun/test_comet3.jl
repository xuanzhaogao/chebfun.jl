# Port of tests/chebfun/test_comet3.m.
using Chebfun, Test
include("../setup.jl")
using .ChebfunPlotsExt: RecipesBase

@testset "chebfun/comet3" begin
    # Real scalar functions.
    fsr1 = chebfun(sin, [-1, 0, 1])
    fsr2 = chebfun(cos, [-1, 0.5, 1])
    fsr3 = chebfun(exp, [-1, -0.5, 1])

    # Real array-valued functions.
    far1 = chebfun(x -> [sin(x), cos(x), exp(x)], [-1, 0, 1])

    # Real quasimatrices.
    fqr1 = Chebfun.cheb2quasi(far1)

    doesNotCrash(fn) = try
        RecipesBase.apply_recipe(Dict{Symbol,Any}(), fn())
        true
    catch
        false
    end

    # Check COMET and COMET3.
    pass = [doesNotCrash(() -> comet3(fsr1, fsr2, fsr3)),
            doesNotCrash(() -> comet3(far1)),
            doesNotCrash(() -> comet3(fqr1))]
    @test all(pass)

    ax = comet3(far1)
    tail = ax.output[1][3]
    data = Chebfun.plotData(Chebfun.extractColumns(far1, 1), Chebfun.extractColumns(far1, 2),
                            Chebfun.extractColumns(far1, 3))
    @test isequal(tail.ZData, vec(data.zLine))
    @test ax.props.View == [-37.5, 30.0]
end
