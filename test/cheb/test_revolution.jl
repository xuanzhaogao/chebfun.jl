# Port of tests/cheb/test_revolution.m.
using Chebfun, Test
using Chebfun: mexp, with_warnings_off

@testset "revolution" begin
    f = chebfun(x -> x, [0, 1])
    result = cheb.revolution(f)

    @test abs(result.surfaceArea - pi*sqrt(2)) < 1e-15
    @test abs(result.volume - pi/3) < 1e-15
    @test abs(result.centroidZ - 3/4) < 1e-15
    @test abs(result.momentOfInertia - pi/10) < 1e-15

    f = chebfun(x -> mexp(-x), [0, Inf])
    result = with_warnings_off("CHEBFUN:UNBNDFUN:sum:slowDecay") do
        cheb.revolution(f)
    end

    @test abs(result.surfaceArea - pi*(sqrt(2) + asinh(1))) < 1e-12
    @test abs(result.volume - pi/2) < 1e-12
    @test abs(result.centroidZ - 1/2) < 1e-6
    @test abs(result.momentOfInertia - pi/8) < 1e-12
end
