using ChebfunCore, Chebfun1D, Test

@testset "chebfun/sound" begin
    y, Fs = sound(chebfun(sin, [0, 0.01]))
    @test Fs == 8192 && length(y) == 81 && y ≈ sin.(ChebfunCore.linspace(0, 0.01, 81))
    f = chebfun(x -> [sin(x), cos(x), exp(x)], [-1, 0, 1])
    @test_throws ChebfunError sound(f)
end
