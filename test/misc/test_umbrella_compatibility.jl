using Test, Chebfun

@testset "Qualified constructor strings" begin
    f = chebfun("Chebfun.sin(x)")
    @test abs(f(0.5) - sin(0.5)) < 10eps()

    g = chebfun2("Chebfun.sin(x)*y")
    @test abs(g(0.5, 0.25) - sin(0.5)*0.25) < 10eps()
end

@testset "Broadcast styles for 1D representations" begin
    @test Base.BroadcastStyle(Union{ChebTech2,ChebFun}) === Chebfun.ChebStyle()
    @test Base.BroadcastStyle(ChebTech2) === Chebfun.ChebStyle()
    @test Base.BroadcastStyle(ChebFun) === Chebfun.ChebStyle()
end
